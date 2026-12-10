"""open-v5 build (training/README.md): train each predicted system on all its targets with the adopted setting (or the open-v4 setting C0
when not adopted), and write the model file in the unchanged format 'superslim-open-v1'. Systems that use fewer catalog columns or sources than the
shared table get zero weights for the others (x_scale 0, W rows 0, first MLP layer columns 0), so the inference code is unchanged.
Usage (training/):  python -u src/export.py build      then  python -u src/export.py check [open_v4_model.npz]"""
import json, os, sys
import numpy as np
import torch
from threadpoolctl import threadpool_limits
import evaluate as V
import pipeline as PL, common as A, export_utils as B

OUT = V.OUT; RES = V.RES; LIM = 10_000_000; MODEL = OUT / 'superslim_open_v5.npz'
C0 = {'F': 'F0', 'S': 'S0', 'D': 'D0'}


def settings():
    ev = {n: A.read(RES / f'eval_{n}.json') for n in V.PREDICTED}
    st = {n: (ev[n]['setting'], ev[n]['hyper']) if ev[n]['adopt'] else (C0, {'K': 24, **ev[n]['c0_hyper']}) for n in V.PREDICTED}
    return ev, st


def blob(names): return np.frombuffer('\n'.join(names).encode(), np.uint8).copy()


def build():
    ev, st = settings(); adopted = [n for n in V.PREDICTED if ev[n]['adopt']]; res = {'adopted_new_setting': adopted, 'settings': {n: {**st[n][0], **st[n][1]} for n in V.PREDICTED}}
    if not adopted:
        res['aborted'] = 'no system adopted: open-v5 is not built'; A.atomic_json(RES / 'build_summary.json', res); print(json.dumps(res)); return
    torch.set_num_threads(6); new_feat = any(st[n][0]['F'] != 'F0' for n in V.PREDICTED); ncat_m = 260 if new_feat else V.NCAT0
    used = set(s for n in V.PREDICTED for s in V.sources(n, st[n][0]['S'])); srcs = [s for s in PL.SYSTEMS if s in used]
    fx, _, cross = V.setup(V.PREDICTED[0]); names = fx['names'].astype(str); X = fx['X_full'][:, :ncat_m]; packed, sc4 = B.pack_q4(X); cidx = {g: i for i, g in enumerate(names)}
    arrays = {'format': np.array('superslim-open-v1'), 'catalog_b': blob(names), 'x_q4': packed, 'x_scale4': sc4, 'x_dim': np.int32(ncat_m), 'systems_b': blob(V.PREDICTED), 'sources_b': blob(srcs)}
    for n in srcs:
        t = cross[f'{n}__targets'].astype(str); codes = cross[f'{n}__codes_q'].astype(np.float32) * float(cross[f'{n}__code_scale']); std = np.maximum(codes.std(0), 1e-6)
        arrays.update({f'cx/{n}/idx': np.array([cidx[g] for g in t], np.int32), f'cx/{n}/codes': cross[f'{n}__codes_q'], f'cx/{n}/scale': cross[f'{n}__code_scale'], f'cx/{n}/std': std.astype(np.float32)})
    prov = {'format': 'superslim-open-v1', 'catalog_columns': ncat_m, 'features': 'features_pca.npz X_full (STRING, ESM-2, Reactome, GO)' + (' + features_v5.npz F_dep (DepMap 24Q4, CC BY 4.0) + F_reg (OmniPath, licence-filtered)' if new_feat else ''),
            'data_manifest': A.read(RES / 'data_manifest.json') if new_feat else None, 'systems': {}}
    for n in V.PREDICTED:
        (sel, h) = st[n]; fx, S_all, cross_n = V.setup(n); sy = V.Sys(n, fx, S_all, cross_n); allr = np.arange(len(sy.tg)); drop = sel['D'] == 'D1'
        ht = V.head_targets(sy, allr, h['K']); Xtr = sy.design(sel['F'], sel['S'], allr, drop=drop, seed=99); Z = np.vstack([ht['Z'], ht['Z']]) if drop else ht['Z']
        Xr = Xtr.astype(np.float64); mu = Xr.mean(0); sd = np.maximum(Xr.std(0), 1e-3); W, fe = V.ridge(Xtr, Z, h['lam_mult']); nets = B.train_nets(fe(Xtr), Z)
        cols, _ = sy.cols(sel['F'], sel['S']); nsrc = len(V.sources(n, sel['S'])) * (PL.KPC + 1); full = list(range(ncat_m)) + list(range(260, 260 + nsrc)); pos = np.array([full.index(c) for c in cols]); d = len(full)
        xm = np.zeros(d, np.float32); xs = np.ones(d, np.float32); xsc = np.zeros(d, np.float32); Wf = np.zeros((d, W.shape[1]), np.float32)
        xm[pos] = mu.astype(np.float32); xs[pos] = sd.astype(np.float32); xsc[pos] = 1; Wf[pos] = W
        for q in nets:
            Wq, s0, b0 = q['0']; Wp = np.zeros((Wq.shape[0], d), np.int8); Wp[:, pos] = Wq; q['0'] = (Wp, s0, b0)
        own = sy.c.own_value(allr); p = f'sys/{n}/'; c = sy.c
        arrays.update({p + 'genes_b': blob(c.genes), p + 'basis_q': ht['basis_q'], p + 'basis_scale': ht['basis_scale'].astype(np.float32), p + 'base16': ht['base'].astype(np.float16), p + 'W': Wf, p + 'x_mean': xm, p + 'x_sd': xs, p + 'x_scale': xsc,
                       p + 's': np.float32(h['s']), p + 'alpha': np.float32(h['alpha']), p + 'own_value': np.float32(own), p + 'has_control': np.array(c.ctrl is not None),
                       p + 'control16': (np.rint(c.ctrl * 4096).astype(np.int16) if c.ctrl is not None else np.zeros(0, np.int16)), p + 'sources_b': blob(V.sources(n, sel['S']))})
        arrays.update(B.mlp_arrays(p.rstrip('/'), nets))
        prov['systems'][n] = {'license': PL.LICENSE[n], 'setting': {**sel, **h}, 'adopted_new_setting': bool(ev[n]['adopt']), 'inputs': [{'file': str(f.relative_to(V.ROOT)), 'sha256': A.sha(f)} for f in S_all[n]['files']],
                              'n_train_targets': int(len(allr)), 'validated': {'signal': ev[n]['new' if ev[n]['adopt'] else 'c0']['signal'], 'open_v4_signal': ev[n]['c0']['signal']}}
        PL.event('V5_SYSTEM_BUILT', system=n); del sy, S_all
    B.write_zip(MODEL, arrays, 'LZ'); sz = os.path.getsize(MODEL); res['P1'] = {'bytes': int(sz), 'pass': bool(sz < LIM), 'sha256': A.sha(MODEL)}
    allf = ' '.join(f['file'].lower() for v in prov['systems'].values() for f in v['inputs']); restricted = ['kaden', 'gse345058', 'a549', 'arch1', 'pan_h1', 'data/lines', 'data' + chr(92) + 'lines']
    res['P3'] = {'no_restricted_inputs': bool(not any(r in allf for r in restricted))}
    A.atomic_json(OUT / 'provenance.json', prov); A.atomic_json(RES / 'build_summary.json', res); PL.event('V5_BUILD_DONE', bytes=int(sz)); print(json.dumps({k: res[k] for k in ('adopted_new_setting', 'P1', 'P3')}))


def check():
    """Systems kept at the open-v4 setting must give the open-v4 predictions (max |diff| < 1e-6) on every catalog gene sample; size; determinism."""
    from superslim import SuperSLIM  # pip install superslim (the package of this repository)
    m5 = SuperSLIM.load(MODEL); m4 = SuperSLIM.load(sys.argv[2]); ev, st = settings(); rng = np.random.default_rng(117)
    genes = list(rng.choice(m4.genes(), 2000, replace=False)); out = {}
    for n in V.PREDICTED:
        a = m5.predict(genes, n).values; b = m4.predict(genes, n).values; out[n] = {'adopted_new_setting': bool(ev[n]['adopt']), 'max_abs_diff_vs_open_v4': float(np.abs(a - b).max()), 'identical': bool(np.array_equal(a, b))}
        if not ev[n]['adopt']: out[n]['pass'] = bool(out[n]['max_abs_diff_vs_open_v4'] < 1e-6)
    out['P4_determinism'] = bool(np.array_equal(m5.predict(genes[:50], 'k562_gwps').values, SuperSLIM.load(MODEL).predict(genes[:50], 'k562_gwps').values))
    A.atomic_json(RES / 'check_vs_open_v4.json', out); print(json.dumps(out, indent=1))
    passed = out['P4_determinism'] and all(out[n]['pass'] for n in V.PREDICTED if not ev[n]['adopt'])
    return 0 if passed else 1


if __name__ == '__main__':
    with threadpool_limits(limits=6):
        raise SystemExit({'build': build, 'check': check}[sys.argv[1]]())
