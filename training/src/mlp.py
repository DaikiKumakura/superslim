"""Small MLP head: training and INT8 quantization."""
import numpy as np
import torch


def quantize_net(net):
    q = {}
    for name, mod in net.named_modules():
        if isinstance(mod, torch.nn.Linear):
            W = mod.weight.data.numpy(); sc = np.maximum(np.abs(W).max(1) / 127, 1e-12); Wq = np.clip(np.rint(W / sc[:, None]), -127, 127).astype(np.int8); q[name] = (Wq, sc.astype(np.float32), mod.bias.data.numpy().astype(np.float16))
    return q

def forward_int8(q, order, X):
    x = X.astype(np.float32)
    for i, name in enumerate(order):
        Wq, sc, b = q[name]; x = x @ (Wq.astype(np.float32) * sc[:, None]).T + b.astype(np.float32)
        if i < len(order) - 1: x = np.maximum(x, 0)
    return x

def mlp_train_predict(Xtr, Ztr, Xte, hidden, wd=1e-3, seeds=3, epochs=300):
    Xt = torch.tensor(Xtr, dtype=torch.float32); Zt = torch.tensor(Ztr, dtype=torch.float32); outs_f = []; outs_q = []
    for sd in range(seeds):
        torch.manual_seed(sd)
        net = torch.nn.Sequential(torch.nn.Linear(Xt.shape[1], hidden), torch.nn.ReLU(), torch.nn.Dropout(0.2), torch.nn.Linear(hidden, hidden), torch.nn.ReLU(), torch.nn.Dropout(0.2), torch.nn.Linear(hidden, Zt.shape[1]))
        opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=wd)
        for ep in range(epochs):
            net.train(); opt.zero_grad(); ((net(Xt) - Zt) ** 2).mean().backward(); opt.step()
        net.eval()
        with torch.no_grad(): outs_f.append(net(torch.tensor(Xte, dtype=torch.float32)).numpy())
        outs_q.append(forward_int8(quantize_net(net), ['0', '3', '6'], Xte))
    return np.mean(outs_f, axis=0), np.mean(outs_q, axis=0)
