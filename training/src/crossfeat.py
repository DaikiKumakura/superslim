"""Features from the same gene's responses in other systems (PCA codes + presence flags)."""
import numpy as np

KPC = 32


def row_features(tg, sources, cross, X, idx):
    n = len(tg); blocks = []; avail = {}
    for L in sources:
        tgi = {t: i for i, t in enumerate(cross[f'{L}__targets'].astype(str))}; codes = cross[f'{L}__codes_q'].astype(np.float32) * float(cross[f'{L}__code_scale'])
        std = np.maximum(codes.std(0), 1e-6); C_ = np.zeros((n, KPC), np.float32); av = np.zeros(n, bool)
        for i, t in enumerate(tg):
            j = tgi.get(t)
            if j is not None: C_[i] = codes[j] / std; av[i] = True
        blocks += [C_, av[:, None].astype(np.float32)]; avail[L] = av
    return np.column_stack([X[idx]] + blocks).astype(np.float32), avail
