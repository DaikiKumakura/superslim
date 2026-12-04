"""Model export helpers: 4-bit feature table, INT8 MLP training/packing, and the LZMA-compressed npz writer."""
import io, lzma, zipfile
import numpy as np
import torch
import mlp

HIDDEN = 128; SEEDS = 2
METHODS = {'stored': zipfile.ZIP_STORED, 'deflate9': zipfile.ZIP_DEFLATED, 'lzma': zipfile.ZIP_LZMA}


def npy_bytes(a):
    b = io.BytesIO(); np.lib.format.write_array(b, np.array(a, order='C', copy=True), allow_pickle=False); return b.getvalue()


def comp_size(data, method):
    if method == 'stored': return len(data)
    if method == 'deflate9':
        c = zipfile.zlib.compressobj(9, zipfile.zlib.DEFLATED, -15); return len(c.compress(data) + c.flush())
    if method == 'lzma': return len(lzma.compress(data, format=lzma.FORMAT_RAW, filters=[{'id': lzma.FILTER_LZMA2, 'preset': 9 | lzma.PRESET_EXTREME}]))
    raise ValueError(method)


def write_zip(path, arrays, mode):
    """mode: 'D9' | 'LZ' | 'BEST'"""
    chosen = {}
    with zipfile.ZipFile(path, 'w') as zf:
        for k, a in arrays.items():
            data = npy_bytes(a)
            if mode == 'D9': m = 'deflate9'
            elif mode == 'LZ': m = 'lzma'
            else: m = min(['stored', 'deflate9', 'lzma'], key=lambda x: comp_size(data, x))
            chosen[k] = m
            zi = zipfile.ZipInfo(k + '.npy', date_time=(2026, 10, 28, 0, 0, 0)); zi.compress_type = METHODS[m]
            if m == 'deflate9': zf._compresslevel = 9; zi._compresslevel = 9
            zf.writestr(zi, data)
    return chosen


def pack_q4(X):
    lev = 7; sc = np.maximum(np.abs(X).max(0) / lev, 1e-8).astype(np.float32); q = (np.clip(np.rint(X / sc), -lev, lev).astype(np.int16) + 8).astype(np.uint8).ravel(); assert q.size % 2 == 0
    return ((q[0::2] << 4) | q[1::2]).astype(np.uint8), sc


def train_nets(Xtr, Ztr):
    """Same recipe as mlp.mlp_train_predict; returns INT8 nets per seed."""
    Xt = torch.tensor(Xtr, dtype=torch.float32); Zt = torch.tensor(Ztr, dtype=torch.float32); nets = []
    for sd in range(SEEDS):
        torch.manual_seed(sd)
        net = torch.nn.Sequential(torch.nn.Linear(Xt.shape[1], HIDDEN), torch.nn.ReLU(), torch.nn.Dropout(0.2), torch.nn.Linear(HIDDEN, HIDDEN), torch.nn.ReLU(), torch.nn.Dropout(0.2), torch.nn.Linear(HIDDEN, Zt.shape[1]))
        opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=1e-3)
        for ep in range(300):
            net.train(); opt.zero_grad(); ((net(Xt) - Zt) ** 2).mean().backward(); opt.step()
        net.eval(); nets.append(mlp.quantize_net(net))
    return nets


def mlp_arrays(L, nets):
    d = {L + '_mlp_n': np.int32(len(nets))}
    for s, q in enumerate(nets):
        for l, name in enumerate(['0', '3', '6']):
            Wq, sc, b = q[name]; d[f'{L}_mlp{s}_w{l}'] = Wq; d[f'{L}_mlp{s}_s{l}'] = sc; d[f'{L}_mlp{s}_b{l}'] = b
    return d
