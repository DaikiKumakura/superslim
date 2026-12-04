"""Per-system head: median base + soft-impute SVD basis, ridge-linear and kNN in latent space, response scale s.
Pure functions used by CV and the final fit; the deployable arrays are exactly what predict() uses."""
import numpy as np
from sklearn.utils.extmath import randomized_svd

K_BASIS, LAM, K_NN = 24, 10., 10
SCALES = [0., .25, .5, .75, 1., 1.25, 1.5]


def soft_impute_basis(R, mask, k=K_BASIS, iters=4, seed=37):
    """R: residual matrix (float32) with arbitrary values where ~mask. Returns basis (k,G) and filled R."""
    F = np.where(mask, R, 0).astype(np.float32)
    for _ in range(iters):
        U, S, Vt = randomized_svd(F, n_components=k, n_iter=4, random_state=seed)
        if mask.all(): break
        rec = (U * S) @ Vt; F[~mask] = rec[~mask]
    return Vt.astype(np.float32), F


def quantize(basis):
    sc = np.maximum(np.abs(basis).max(1) / 127, 1e-10).astype(np.float32)
    q = np.clip(np.rint(basis / sc[:, None]), -127, 127).astype(np.int8)
    return q, sc


def fit(Y, targets_idx, X, control, group=None, lam=LAM, k_nn=K_NN, k_basis=K_BASIS, xscale=None, weights=None, basis=None):
    """Y: (n,G) with NaN; targets_idx: catalog index per row; X: catalog feature table; control: (G,)."""
    mask = np.isfinite(Y); group = np.zeros(len(Y), int) if group is None else np.asarray(group, int)
    gids = sorted(set(group.tolist())); bases = []
    for g in gids:
        b = np.nanmedian(np.where(mask[group == g], Y[group == g], np.nan), axis=0).astype(np.float32); bases.append(np.where(np.isfinite(b), b, 0))
    bases = np.stack(bases); gmap = {g: i for i, g in enumerate(gids)}; base = bases[gmap[gids[0]]]
    rowbase = bases[[gmap[g] for g in group]]
    R = np.where(mask, Y - rowbase, 0).astype(np.float32)
    if basis is not None: B = np.asarray(basis, np.float32); F = R; rwt = None  # externally supplied basis (shared-basis study); missing entries stay 0
    elif weights is None: B, F = soft_impute_basis(R, mask, k_basis); rwt = None
    else:
        rwt = np.asarray(weights, np.float64); rwt = rwt / rwt.mean(); sw = np.sqrt(rwt).astype(np.float32)[:, None]; B, Fs = soft_impute_basis(R * sw, mask, k_basis); F = Fs / sw
    q, sc = quantize(B); Bq = q.astype(np.float32) * sc[:, None]
    Z = np.linalg.solve(Bq @ Bq.T + 1e-7 * np.eye(len(Bq)), Bq @ F.T).T.astype(np.float32)
    Xr = X[targets_idx].astype(np.float64); mu = Xr.mean(0); sd = np.maximum(Xr.std(0), 1e-3); Xs = (Xr - mu) / sd
    if xscale is not None: Xs = Xs * np.asarray(xscale, np.float64)
    if rwt is None: A = Xs.T @ Xs / len(Xs) + lam * np.eye(Xs.shape[1]); W = np.linalg.solve(A, Xs.T @ Z / len(Xs)).astype(np.float32)
    else: A = Xs.T @ (Xs * rwt[:, None]) / len(Xs) + lam * np.eye(Xs.shape[1]); W = np.linalg.solve(A, Xs.T @ (Z * rwt[:, None]) / len(Xs)).astype(np.float32)
    An = Xs / np.maximum(np.linalg.norm(Xs, axis=1, keepdims=True), 1e-8)
    return {'base': base, 'bases': bases, 'group_ids': np.array(gids, np.int8), 'basis_q': q, 'basis_scale': sc, 'x_mean': mu.astype(np.float32), 'x_sd': sd.astype(np.float32), 'W': W,
            'anchor_norm': An.astype(np.float32), 'anchor_latent': Z, 'anchor_target_idx': np.asarray(targets_idx, np.int32),
            'control': control.astype(np.float32), 'k_nn': np.array(k_nn), **({} if xscale is None else {'x_scale': np.asarray(xscale, np.float32)})}


def latent(m, X, idx, mode, exclude_self=False):
    Xs = (X[idx].astype(np.float32) - m['x_mean']) / m['x_sd']; out = {}
    if 'x_scale' in m: Xs = Xs * m['x_scale']
    out['lin'] = Xs @ m['W']
    Q = Xs / np.maximum(np.linalg.norm(Xs, axis=1, keepdims=True), 1e-8); S = Q @ m['anchor_norm'].T
    if exclude_self: S = np.where(np.asarray(idx)[:, None] == m['anchor_target_idx'][None, :], -2, S)
    k = min(int(m['k_nn']), S.shape[1]); nb = np.argsort(-S, axis=1, kind='stable')[:, :k]
    out['knn'] = m['anchor_latent'][nb].mean(1); out['ens'] = (out['lin'] + out['knn']) / 2
    return out if mode is None else out[mode]


def post(p, control, tgt_genes, genes_pos, ratio):
    p = np.maximum(p + control, 0) - control
    for i, g in enumerate(tgt_genes):
        j = genes_pos.get(g)
        if j is not None: p[i, j] = ratio * control[j]
    return p


def predict_raw(m, z, s, group=0):
    B = m['basis_q'].astype(np.float32) * m['basis_scale'][:, None]
    ids = list(m['group_ids']); base = m['bases'][ids.index(group)] if group in ids else m['bases'][0]
    return base + s * (z @ B)
