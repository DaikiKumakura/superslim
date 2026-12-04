"""Stream a KOLF2.1J CRISPRi h5ad (figshare+ 27261219, CC BY 4.0; X = log1p(CPM), CSR) into per-target mean responses (delta of mean log expression vs NTC cells).
Run: python -u data_prep/kolf_pseudobulk.py [input.h5ad] [output.npz]   (defaults: KOLF_Strong_Perturbations.h5ad -> kolf2_strong_means_log.npz in data/external/kolf2_1j)
Rules: all cells of a target (perturbed or not), NTC = gene_target 'NTC', targets with >= 30 cells, genes detected in >= 1% of NTC cells."""
import sys, json
from pathlib import Path
import h5py
import numpy as np
import scipy.sparse as sp

D = Path(__file__).resolve().parents[1] / 'data' / 'external' / 'kolf2_1j'
inp = Path(sys.argv[1]) if len(sys.argv) > 1 else D / 'KOLF_Strong_Perturbations.h5ad'; out = Path(sys.argv[2]) if len(sys.argv) > 2 else D / 'kolf2_strong_means_log.npz'
MIN_CELLS = 30; MIN_DET = 0.01; CH = 100000
f = h5py.File(inp, 'r'); o = f['obs']['gene_target']; cats = np.array(o['categories'][...]).astype(str); codes = o['codes'][...].astype(np.int64)
genes = np.array(f['var']['_index'][...]).astype(str); ntc = int(np.flatnonzero(cats == 'NTC')[0]); K = len(cats); cnt = np.bincount(codes, minlength=K)
if 'pre_z_normalization' in f.get('layers', {}):  # big file: X is z-scored; the log1p(CPM) values are in the CSC layer pre_z_normalization
    M = f['layers']['pre_z_normalization']; n, G = [int(v) for v in M.attrs['shape']]; ip = M['indptr'][...].astype(np.int64); GC = 400; blocks = []; det = np.zeros(G, np.float64); T = sp.csr_matrix((np.ones(n), (codes, np.arange(n))), shape=(K, n)); isn = codes == ntc
    for g0 in range(0, G, GC):
        g1 = min(g0 + GC, G); s, e = int(ip[g0]), int(ip[g1]); X = sp.csc_matrix((M['data'][s:e].astype(np.float64), M['indices'][s:e], ip[g0:g1 + 1] - s), shape=(n, g1 - g0))
        blocks.append((T @ X).toarray()); det[g0:g1] = X.tocsr()[isn].getnnz(axis=0) if isn.any() else 0
        if (g0 // GC) % 10 == 0: print(f'genes {g1}/{G}', flush=True)
    sums = np.concatenate(blocks, axis=1)
else:  # small subset files: log1p(CPM) in X (CSR)
    n, G = [int(v) for v in f['X'].attrs['shape']]; indptr = f['X']['indptr'][...]; sums_s = sp.csr_matrix((K, G), dtype=np.float64); det = np.zeros(G, np.float64)
    for a in range(0, n, CH):
        b = min(a + CH, n); s, e = int(indptr[a]), int(indptr[b]); X = sp.csr_matrix((f['X']['data'][s:e].astype(np.float64), f['X']['indices'][s:e], indptr[a:b + 1] - s), shape=(b - a, G))
        T = sp.csr_matrix((np.ones(b - a), (codes[a:b], np.arange(b - a))), shape=(K, b - a)); sums_s = sums_s + T @ X; m = codes[a:b] == ntc
        if m.any(): det += X[m].getnnz(axis=0)
        print(f'{b}/{n}', flush=True)
    sums = sums_s.toarray()
ctrl = sums[ntc] / cnt[ntc]; gk = np.flatnonzero(det / cnt[ntc] >= MIN_DET)
keep = np.array([k for k in range(K) if k != ntc and cnt[k] >= MIN_CELLS and cats[k].lower() not in ('non-targeting', 'control')])
Y = (sums[keep][:, gk] / cnt[keep][:, None] - ctrl[gk][None, :]).astype(np.float32)
np.savez_compressed(out, targets=cats[keep], genes=genes[gk], Y=Y, ntc_mean=ctrl[gk].astype(np.float32), counts=cnt[keep], n_ntc=int(cnt[ntc]), source=str(inp.name))
print(json.dumps({'targets': int(len(keep)), 'genes': int(len(gk)), 'ntc_cells': int(cnt[ntc]), 'cells': int(n), 'median_cells_per_target': float(np.median(cnt[keep]))}))
