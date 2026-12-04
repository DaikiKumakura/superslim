"""open-v5 evaluation (training/README.md). Data, split and metrics come from pipeline.py.
Usage (training/):  python -u src/evaluate.py eval [system ...]
Per system: stage 1 (F x S x D x lambda, ridge only, K=24) -> stage 2 (K x lambda x s x alpha with MLP) on the dev 5-fold CV, selected by mean
target-specific signal under an MAE constraint; then ONE final held-out evaluation of the selected setting and of C0 (open-v4 setting), paired."""
import json, os, sys, traceback
import numpy as np
import torch
from threadpoolctl import threadpool_limits
import pipeline as PL, common as A, head as H, mlp as MLP, stats_utils as SU

ROOT = A.ROOT; OUT = ROOT / 'runs' / 'open-v5'; RES = OUT / 'results'; V4REF = A.read(ROOT / 'reference' / 'open_v4.json')  # open-v4 setting, dev MAE and final signal per system
PREDICTED = [n for n in PL.SYSTEMS if n != 'hipsc']; NCAT0 = 194; BLK = {'dep': (194, 227), 'reg': (227, 260)}
FEATS = {'F0': [], 'F1': ['dep'], 'F2': ['reg'], 'F3': ['dep', 'reg']}; DROP_P = 0.3; KS = [16, 24, 32, 48]; MAE_TOL = 1.005; BOOT = 5000


def config():
    RES.mkdir(parents=True, exist_ok=True)
    cfg = {f'{n}_sha256': A.sha(ROOT / 'src' / f'{n}.py') for n in ('evaluate', 'features', 'pipeline', 'head', 'mlp', 'crossfeat', 'common')}
    p = OUT / 'config_run.json'
    if p.exists(): assert A.read(p) == cfg, 'Source changed since this run started: use a new runs/ folder or delete config_run.json on purpose.'
    else: A.atomic_json(p, cfg)


def sources(name, S):
    return PL.sources_for(name) if S == 'S0' else [m for m in PL.SYSTEMS if m != name]


class Sys:
    """One predicted system: a pipeline context per source set, on the extended catalog features (194 + F_dep 33 + F_reg 33)."""
    def __init__(self, name, feat_ext, S_all, cross):
        self.name = name; self.ctx = {S: PL.Ctx(S_all[name], feat_ext, cross, sources(name, S)) for S in ('S0', 'S1')}; c = self.c = self.ctx['S0']
        self.Y, self.tg, self.dev, self.fin, self.fold = c.Y, c.tg, c.dev, c.fin, c.fold; self.ncat = c.ncat

    def cols(self, F, S):
        cat = list(range(NCAT0)) + [j for b in FEATS[F] for j in range(*BLK[b])]; nsrc = self.ctx[S].R.shape[1] - self.ncat
        return np.array(cat + list(range(self.ncat, self.ncat + nsrc))), len(cat)

    def design(self, F, S, rows, drop=False, cold=False, seed=0):
        """Raw input rows for setting (F, S); drop: append a copy with each source block missing with prob 0.3; cold: all source blocks missing."""
        cols, ncat = self.cols(F, S); M = self.ctx[S].R[rows][:, cols].copy(); nsrc = (M.shape[1] - ncat) // (PL.KPC + 1)
        if cold: M[:, ncat:] = 0
        if drop:
            Mc = M.copy(); rng = np.random.default_rng(117 + seed)
            for j in range(nsrc):
                m = rng.random(len(Mc)) < DROP_P; Mc[np.ix_(m, np.arange(ncat + j * (PL.KPC + 1), ncat + (j + 1) * (PL.KPC + 1)))] = 0
            M = np.vstack([M, Mc])
        return M


def head_targets(sy, tr, K):
    """Basis, per-row latent targets and base from Y[tr] only (identical to head.fit)."""
    hd = H.fit(sy.Y[tr], np.arange(len(tr)), np.zeros((len(tr), 1), np.float32), np.zeros(sy.Y.shape[1], np.float32), np.zeros(len(tr), int), lam=PL.LAM0, k_basis=K, xscale=np.ones(1))
    return {'Bm': hd['basis_q'].astype(np.float32) * hd['basis_scale'][:, None], 'Z': hd['anchor_latent'], 'base': hd['bases'][0], 'basis_q': hd['basis_q'], 'basis_scale': hd['basis_scale']}


def ridge(Xtr, Z, lam_mult):
    """Exactly head.fit's ridge (no weights, xscale 1) and the feature standardization of the open-v4 design."""
    Xr = Xtr.astype(np.float64); mu = Xr.mean(0); sd = np.maximum(Xr.std(0), 1e-3); Xs = (Xr - mu) / sd
    Am = Xs.T @ Xs / len(Xs) + PL.LAM0 * lam_mult * np.eye(Xs.shape[1]); W = np.linalg.solve(Am, Xs.T @ Z / len(Xs)).astype(np.float32)
    mu32, sd32, one = mu.astype(np.float32), sd.astype(np.float32), np.ones(Xs.shape[1], np.float32)
    return W, (lambda M: ((M.astype(np.float32) - mu32) / sd32 * one).astype(np.float32))


def fit_predict(sy, F, S, D, K, lam, tr, te, mlp=True, cold=False, seed=0, ht=None):
    """Latent predictions for te under one setting. Returns dict with ht, Zl (ridge), zm (MLP or None), fe, W."""
    ht = ht or head_targets(sy, tr, K); drop = D == 'D1'; Xtr = sy.design(F, S, tr, drop=drop, seed=seed); Z = np.vstack([ht['Z'], ht['Z']]) if drop else ht['Z']
    W, fe = ridge(Xtr, Z, lam); Xte = fe(sy.design(F, S, te, cold=cold)); out = {'ht': ht, 'Zl': Xte @ W, 'W': W, 'fe': fe, 'Xtr': fe(Xtr), 'Ztr': Z, 'Xte': Xte}
    out['zm'] = MLP.mlp_train_predict(out['Xtr'], Z, Xte, 128, seeds=2)[1] if mlp else None
    return out


def to_P(sy, o, s, a, te, own):
    z = o['Zl'] if a == 0 or o['zm'] is None else (1 - a) * o['Zl'] + a * o['zm']
    return sy.c.post((o['ht']['base'] + s * (z @ o['ht']['Bm'])).astype(np.float32), te, own)


def stage1(sy):
    p = RES / f'stage1_{sy.name}.json'
    if p.exists(): return A.read(p)
    acc = {}
    for f in range(5):
        te = sy.dev[sy.fold[sy.dev] == f]; tr = sy.dev[sy.fold[sy.dev] != f]; ht = head_targets(sy, tr, 24); own = sy.c.own_value(tr)
        for S in ('S0', 'S1'):
            for F in FEATS:
                for D in ('D0', 'D1'):
                    for lam in PL.LAMS:
                        o = fit_predict(sy, F, S, D, 24, lam, tr, te, mlp=False, seed=f, ht=ht)
                        for s in PL.SS:
                            mae, _, sig = sy.c.metrics(to_P(sy, o, s, 0., te, own), te); k = f'{F}|{S}|{D}|lam{lam}|s{s}'; acc.setdefault(k, [[], []]); acc[k][0].append(mae); acc[k][1].append(sig)
        PL.event('V5_STAGE1_FOLD', system=sy.name, fold=f)
    grid = {k: {'mae': float(np.concatenate(v[0]).mean()), 'signal': float(np.concatenate(v[1]).mean())} for k, v in acc.items()}
    cfg = {}  # per (F,S,D,lam): the s with the lowest MAE
    for k, v in grid.items():
        base = k.rsplit('|', 1)[0]
        if base not in cfg or v['mae'] < cfg[base]['mae']: cfg[base] = {**v, 's': float(k.rsplit('|s', 1)[1])}
    ref = {lam: cfg[f'F0|S0|D0|lam{lam}']['mae'] for lam in PL.LAMS}
    valid = {k: v for k, v in cfg.items() if v['mae'] <= MAE_TOL * ref[float(k.split('|lam')[1])]}
    best = max(valid, key=lambda k: valid[k]['signal']); F, S, D, _ = best.split('|')
    r = {'system': sy.name, 'grid': grid, 'per_setting': cfg, 'reference_mae': {str(k): v for k, v in ref.items()}, 'selected': {'F': F, 'S': S, 'D': D}, 'selected_key': best}
    A.atomic_json(p, r); PL.event('V5_STAGE1_DONE', system=sy.name, **r['selected']); return r


def stage2(sy, sel):
    p = RES / f'stage2_{sy.name}.json'
    if p.exists(): return A.read(p)
    F, S, D = sel['F'], sel['S'], sel['D']; acc = {}; torch.set_num_threads(6)
    for K in KS:
        for f in range(5):
            te = sy.dev[sy.fold[sy.dev] == f]; tr = sy.dev[sy.fold[sy.dev] != f]; ht = head_targets(sy, tr, K); own = sy.c.own_value(tr); zm = None
            for lam in PL.LAMS:
                o = fit_predict(sy, F, S, D, K, lam, tr, te, mlp=zm is None, seed=f, ht=ht)  # the MLP does not depend on lambda: train once per fold and K
                zm = o['zm'] if zm is None else zm; o['zm'] = zm
                for s in PL.SS:
                    for a in PL.ALPHAS:
                        mae, _, sig = sy.c.metrics(to_P(sy, o, s, a, te, own), te); k = f'K{K}|lam{lam}|s{s}|a{a}'; acc.setdefault(k, [[], []]); acc[k][0].append(mae); acc[k][1].append(sig)
            PL.event('V5_STAGE2_FOLD', system=sy.name, K=K, fold=f)
    grid = {k: {'mae': float(np.concatenate(v[0]).mean()), 'signal': float(np.concatenate(v[1]).mean())} for k, v in acc.items()}
    c0 = V4REF[sy.name]['dev']['best_mae']; valid = {k: v for k, v in grid.items() if v['mae'] <= MAE_TOL * c0}
    best = max(valid, key=lambda k: valid[k]['signal']) if valid else min(grid, key=lambda k: grid[k]['mae'])
    K, lam, s, a = best.split('|'); hyper = {'K': int(K[1:]), 'lam_mult': float(lam[3:]), 's': float(s[1:]), 'alpha': float(a[1:])}
    r = {'system': sy.name, 'setting': sel, 'grid': grid, 'c0_dev_mae': c0, 'n_valid': len(valid), 'selected_key': best, 'hyper': hyper}
    A.atomic_json(p, r); PL.event('V5_STAGE2_DONE', system=sy.name, **hyper); return r


def ci(v, lo=0.25, hi=99.75, rng=None):
    m = len(v); b = [v[rng.integers(0, m, m)].mean() for _ in range(BOOT)]; return [float(x) for x in np.percentile(b, [lo, hi])]


def ci_ratio(d, b, rng, lo=0.25, hi=99.75):
    m = len(d); v = []
    for _ in range(BOOT): i = rng.integers(0, m, m); v.append(d[i].mean() / b[i].mean())
    return [float(x) for x in np.percentile(v, [lo, hi])]


def extra(sy, P, rows, ref):
    """DEG recall and sign agreement on the observed top-100 |change| genes (own gene excluded), and perturbation discrimination."""
    Y = sy.Y[rows]; rec = []; sgn = []
    for k, i in enumerate(rows):
        ok = np.isfinite(Y[k]).copy(); j = sy.c.gpos.get(sy.tg[i])
        if j is not None: ok[j] = False
        idx = np.flatnonzero(ok); top_o = idx[np.argsort(-np.abs(Y[k, idx]))[:100]]; top_p = idx[np.argsort(-np.abs(P[k, idx]))[:100]]
        rec.append(len(np.intersect1d(top_o, top_p)) / 100); sgn.append(float(np.mean(np.sign(P[k, top_o]) == np.sign(Y[k, top_o]))))
    return {'deg_recall_top100': float(np.mean(rec)), 'sign_agreement_top100': float(np.mean(sgn)), 'discrimination': SU.centroid_acc(P, np.nan_to_num(Y), ref)}


def final(sy, st1, st2):
    p = RES / f'eval_{sy.name}.json'
    if p.exists(): return A.read(p)
    torch.set_num_threads(6); rng = np.random.default_rng(117); dev, fin = sy.dev, sy.fin; own = sy.c.own_value(dev); v4 = V4REF[sy.name]; h4 = v4['hyper']; sel = st2['setting']; h = st2['hyper']
    o0 = fit_predict(sy, 'F0', 'S0', 'D0', 24, h4['lam_mult'], dev, fin); P0 = to_P(sy, o0, h4['s'], h4['alpha'], fin, own)
    o1 = fit_predict(sy, sel['F'], sel['S'], sel['D'], h['K'], h['lam_mult'], dev, fin, seed=99); P1 = to_P(sy, o1, h['s'], h['alpha'], fin, own)
    m0, z0, s0 = sy.c.metrics(P0, fin); m1, z1, s1 = sy.c.metrics(P1, fin); Pb = sy.c.post(np.tile(o1['ht']['base'], (len(fin), 1)).astype(np.float32), fin, own); mb, _, sb = sy.c.metrics(Pb, fin)
    ds = s1 - s0; dm = m1 - m0; dz = z1 - m1; db = mb - m1
    res = {'system': sy.name, 'setting': sel, 'hyper': h, 'c0_hyper': h4, 'n_final': int(len(fin)),
           'c0': {'signal': float(s0.mean()), 'mae': float(m0.mean()), 'recorded_open_v4_signal': v4['final']['signal'], 'replicates_open_v4': bool(abs(s0.mean() - v4['final']['signal']) < 1e-4)},
           'new': {'signal': float(s1.mean()), 'mae': float(m1.mean()), 'zero_mae': float(z1.mean()), 'base_mae': float(mb.mean()), 'signal_ci95': SU.ci_abs(s1, rng), 'gain_vs_zero_ci95': [100 * x for x in SU.ci_rel(dz, z1, rng)], 'gain_vs_base_ci95': [100 * x for x in SU.ci_rel(db, mb, rng)]},
           'paired': {'signal_diff': float(ds.mean()), 'signal_diff_ci995': ci(ds, rng=rng), 'mae_rel_change_percent': float(100 * dm.mean() / m0.mean()), 'mae_rel_change_ci995': [100 * x for x in ci_ratio(dm, m0, rng)]}}
    n = res['new']; pr = res['paired']
    res['gates'] = {'improve': bool(pr['signal_diff_ci995'][0] > 0), 'no_mae_worsening': bool(pr['mae_rel_change_ci995'][1] < 1.0), 'G1': bool(n['signal_ci95'][0] > 0.05), 'G2': bool(n['gain_vs_zero_ci95'][0] > 0), 'G3': bool(n['gain_vs_base_ci95'][0] > 0)}
    res['adopt'] = bool(all(res['gates'].values()))
    # descriptive (not used for adoption)
    d = {}; oc0 = fit_predict(sy, 'F0', 'S0', 'D0', 24, h4['lam_mult'], dev, fin, cold=True); oc1 = fit_predict(sy, sel['F'], sel['S'], sel['D'], h['K'], h['lam_mult'], dev, fin, cold=True, seed=99)
    d['cold_start_signal'] = {'c0': float(sy.c.metrics(to_P(sy, oc0, h4['s'], h4['alpha'], fin, own), fin)[2].mean()), 'new': float(sy.c.metrics(to_P(sy, oc1, h['s'], h['alpha'], fin, own), fin)[2].mean())}
    d['baselines_signal'] = {'base_only': float(sb.mean()), 'ridge_only_new': float(sy.c.metrics(to_P(sy, o1, h['s'], 0., fin, own), fin)[2].mean())}
    Xa = o1['Xtr'][:len(dev)]; Za = o1['Ztr'][:len(dev)]; An = Xa / np.maximum(np.linalg.norm(Xa, axis=1, keepdims=True), 1e-8); Q = o1['Xte'] / np.maximum(np.linalg.norm(o1['Xte'], axis=1, keepdims=True), 1e-8)
    nb = np.argsort(-(Q @ An.T), axis=1, kind='stable')[:, :10]; d['baselines_signal']['knn10_latent'] = float(sy.c.metrics(sy.c.post((o1['ht']['base'] + h['s'] * (Za[nb].mean(1) @ o1['ht']['Bm'])).astype(np.float32), fin, own), fin)[2].mean())
    cols, ncat = sy.cols('F0', sel['S']); Ms = sy.ctx[sel['S']].R[:, cols][:, ncat:]
    if Ms.shape[1]:
        W, fe = ridge(Ms[dev], o1['ht']['Z'], h['lam_mult']); d['baselines_signal']['sources_only_ridge'] = float(sy.c.metrics(sy.c.post((o1['ht']['base'] + h['s'] * (fe(Ms[fin]) @ W @ o1['ht']['Bm'])).astype(np.float32), fin, own), fin)[2].mean())
    d['extra'] = {'c0': extra(sy, P0, fin, o0['ht']['base']), 'new': extra(sy, P1, fin, o1['ht']['base'])}
    Y = sy.Y[fin]; ok = np.isfinite(Y); orc = {}
    for K in KS:
        ht = head_targets(sy, dev, K); R_ = np.where(ok, Y - ht['base'], 0); Bm = ht['Bm']; Zo = np.linalg.solve(Bm @ Bm.T, Bm @ R_.T).T
        orc[str(K)] = float(sy.c.metrics(sy.c.post((ht['base'] + Zo @ Bm).astype(np.float32), fin, own), fin)[2].mean())
    d['basis_oracle_signal'] = orc; res['descriptive'] = d
    res['per_target'] = {'targets': [str(sy.tg[i]) for i in fin], 'signal_c0': s0.astype(float).round(6).tolist(), 'signal_new': s1.astype(float).round(6).tolist(), 'mae_c0': m0.astype(float).round(7).tolist(), 'mae_new': m1.astype(float).round(7).tolist()}
    A.atomic_json(p, res); PL.event('V5_EVAL_DONE', system=sy.name, adopt=res['adopt'], **res['gates']); return res


def setup(target):
    """Loads one system at a time and keeps only the target's responses (lower peak memory)."""
    A.OUT = OUT; feat = A.stage_features(); cidx = {g: i for i, g in enumerate(feat['names'].astype(str))}; cross = {}; S_all = {}
    for n in PL.SYSTEMS:
        s = PL.load_system(n, cidx); cross.update(PL.make_codes(s))
        if n == target: S_all[n] = s
        del s
    z = A.load(A.DATA / 'features_v5.npz'); assert list(z['names'].astype(str)) == list(feat['names'].astype(str))
    fx = dict(feat); fx['X_full'] = np.column_stack([feat['X_full'], z['F_dep'], z['F_reg']]).astype(np.float32); return fx, S_all, cross


if __name__ == '__main__':
    try:
        with threadpool_limits(limits=6):
            config()
            for n in (sys.argv[2:] or PREDICTED):
                fx, S_all, cross = setup(n); sy = Sys(n, fx, S_all, cross); s1 = stage1(sy); s2 = stage2(sy, s1['selected']); r = final(sy, s1, s2); del sy, S_all
                print(n, r['setting'], r['hyper'], 'c0', round(r['c0']['signal'], 4), 'new', round(r['new']['signal'], 4), r['gates'], 'adopt', r['adopt'], flush=True)
    except BaseException as e:
        A.OUT = OUT; A.event('INTERRUPTED_OR_ERROR', error=repr(e), traceback=traceback.format_exc(), resume_command='python -u src/evaluate.py ' + ' '.join(sys.argv[1:])); raise
