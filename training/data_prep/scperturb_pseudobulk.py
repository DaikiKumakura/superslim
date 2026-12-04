"""Stream a scPerturb h5ad (dense raw counts X, obs['perturbation'], control label 'control', var index = gene symbols) into per-target mean responses:
mean of log1p(CP10k) per target minus the mean over control cells. Rules: targets with >= 30 cells; output genes detected in >= 1% of control cells.
Run: python -u data_prep/scperturb_pseudobulk.py <input.h5ad> <output.npz>"""
import sys, json
from pathlib import Path
import h5py
import numpy as np
import scipy.sparse as sp

inp, out = Path(sys.argv[1]), Path(sys.argv[2]); MIN_CELLS = 30; MIN_DET = 0.01; CH = 8000
f = h5py.File(inp, 'r'); o = f['obs']['perturbation']; cats = np.array(o['categories'][...]).astype(str); codes = o['codes'][...].astype(np.int64)
v = f['var']; idx = v.attrs['_index']; genes = np.array(v[idx.decode() if isinstance(idx, bytes) else idx][...]).astype(str); ctl = int(np.flatnonzero(cats == 'control')[0]); K = len(cats); n, G = f['X'].shape
cnt = np.bincount(codes[codes >= 0], minlength=K); sums = np.zeros((K, G)); det = np.zeros(G)
for a in range(0, n, CH):
    b = min(a + CH, n); X = f['X'][a:b].astype(np.float64); tot = X.sum(1, keepdims=True); L = np.log1p(X / np.maximum(tot, 1) * 1e4); c = codes[a:b]
    ok = c >= 0; T = sp.csr_matrix((np.ones(ok.sum()), (c[ok], np.flatnonzero(ok))), shape=(K, b - a)); sums += T @ L; m = c == ctl; det += (X[m] > 0).sum(0)
    print(f'{b}/{n}', flush=True)
mc = sums[ctl] / cnt[ctl]; gk = np.flatnonzero(det / cnt[ctl] >= MIN_DET)
keep = np.array([k for k in range(K) if k != ctl and cnt[k] >= MIN_CELLS])
Y = (sums[keep][:, gk] / cnt[keep][:, None] - mc[gk][None, :]).astype(np.float32)
np.savez_compressed(out, targets=cats[keep], genes=genes[gk], Y=Y, ntc_mean=mc[gk].astype(np.float32), counts=cnt[keep], n_ntc=int(cnt[ctl]), source=inp.name)
print(json.dumps({'targets': int(len(keep)), 'genes': int(len(gk)), 'control_cells': int(cnt[ctl]), 'cells': int(n), 'median_cells_per_target': float(np.median(cnt[keep]))}))
