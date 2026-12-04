"""Data loading, the fixed gene split, cross-system response codes and the per-system evaluation context shared by evaluate.py and export.py.
The inputs (per-target mean responses) are listed with their sources and SHA-256 in training/README.md; the split is read from splits/genes.tsv."""
import csv
import numpy as np
from sklearn.decomposition import PCA
import common as A
import crossfeat as CF

ROOT = A.ROOT; EXT = A.DATA / 'external'; LAM0 = 30.; LAMS = [1., .3]; SS = [1.0, 1.5]; ALPHAS = [0., .25, .5]; KPC = CF.KPC
SOURCES_V2 = ['k562_gwps', 'hct116', 'hek293t', 'hipsc', 'cd4_rest', 'cd4_stim8hr', 'cd4_stim48hr']
SYSTEMS = SOURCES_V2 + ['kolf2_strong', 'rpe1_essential', 'jurkat_essential', 'hepg2_essential']  # hipsc is a response source only
ESSENTIAL = ['rpe1_essential', 'jurkat_essential', 'hepg2_essential']
LICENSE = {'k562_gwps': 'CC BY 4.0 (Zenodo 13350497)', 'hct116': 'CC BY-NC-SA 4.0 (X-Atlas/Orion)', 'hek293t': 'CC BY-NC-SA 4.0 (X-Atlas/Orion)', 'hipsc': 'MIT (figshare 26819743)',
           'cd4_rest': 'MIT with use terms (CZ Virtual Cell Models)', 'cd4_stim8hr': 'MIT with use terms (CZ Virtual Cell Models)', 'cd4_stim48hr': 'MIT with use terms (CZ Virtual Cell Models)',
           'kolf2_strong': 'CC BY 4.0 (figshare+ 27261219, KOLF2.1J strong perturbations)', 'rpe1_essential': 'CC BY 4.0 (scPerturb Zenodo 13350497; Replogle 2022 RPE1)',
           'jurkat_essential': 'CC BY 4.0 as redistributed by scPerturb (Zenodo 13350497; Nadig 2024 Jurkat; original GEO GSE264667 states no separate licence)',
           'hepg2_essential': 'CC BY 4.0 as redistributed by scPerturb (Zenodo 13350497; Nadig 2024 HepG2; original GEO GSE264667 states no separate licence)'}


def event(kind, **kw): A.event(kind, **kw)


def read_splits():
    """gene -> (set, fold): 'final' genes are held out for the one final evaluation; 'dev' genes carry a fold 0-4 for cross-validation."""
    with open(ROOT / 'splits' / 'genes.tsv', encoding='utf-8') as f:
        return {r['gene']: (r['set'], int(r['fold'])) for r in csv.DictReader(f, delimiter='\t')}


SPLIT = read_splits()


def sources_for(name):
    """Response sources of the open-v4 design: the open-v2 systems (with hipsc) except the system itself."""
    return [m for m in SOURCES_V2 if m != name]


def load_raw(name):
    """(targets, genes, Y float32, control mean or None, input files) for one system."""
    if name == 'k562_gwps':
        p = EXT / 'k562_gwps_means_log.npz'; z = np.load(p, allow_pickle=True); lab = z['labels'].astype(str); ci = int(np.flatnonzero(lab == 'control')[0]); D = (z['means'] - z['means'][ci]).astype(np.float32)
        keep = np.array([l not in ('control', 'non-targeting') and c >= 30 for l, c in zip(lab, z['counts'])])
        return lab[keep], z['genes'].astype(str), D[keep], z['means'][ci].astype(np.float32), [p]
    if name in ('hct116', 'hek293t'):
        p = EXT / 'orion' / f'orion_{name.upper()}_delta.npz'; z = np.load(p, allow_pickle=True); return z['targets'].astype(str), z['genes'].astype(str), z['Y'].astype(np.float32), z['ntc_mean'].astype(np.float32), [p]
    if name in ESSENTIAL:
        p = EXT / 'scperturb' / f'{name}_means_log.npz'; z = np.load(p, allow_pickle=True); return z['targets'].astype(str), z['genes'].astype(str), z['Y'].astype(np.float32), z['ntc_mean'].astype(np.float32), [p]
    if name == 'kolf2_strong':
        p = EXT / 'kolf2_1j' / 'kolf2_strong_means_log.npz'; z = np.load(p, allow_pickle=True); return z['targets'].astype(str), z['genes'].astype(str), z['Y'].astype(np.float32), z['ntc_mean'].astype(np.float32), [p]
    if name == 'hipsc':
        p = EXT / 'hipsci_crispri' / 'hipsci_lfc.npz'; z = np.load(p, allow_pickle=True); return z['targets'].astype(str), z['genes'].astype(str), z['Y'].astype(np.float32), None, [p]
    state = {'cd4_rest': 'Rest', 'cd4_stim8hr': 'Stim8hr', 'cd4_stim48hr': 'Stim48hr'}[name]; p = EXT / 'cd4_marson' / f'cd4_{state}_pseudobulk.npz'; z = np.load(p, allow_pickle=True)
    cnt = z['counts'].astype(np.float64); tot = z['total_umi'].astype(np.float64); nt = z['nt_counts'].astype(np.float64); ctrl = np.log1p(1e4 * nt / float(z['nt_total'])); Y = np.log1p(1e4 * cnt / tot[:, None]) - ctrl[None, :]; keep = z['n_cells'] >= 30
    return z['targets'].astype(str)[keep], z['genes'].astype(str), Y[keep].astype(np.float32), ctrl.astype(np.float32), [p]


def load_system(name, cidx):
    tg, genes, Y, ctrl, files = load_raw(name); seen = set(); keep = []
    for i, t in enumerate(tg):
        if t in cidx and t not in seen: seen.add(t); keep.append(i)
    keep = np.array(keep); return {'name': name, 'tg': tg[keep], 'genes': genes, 'Y': Y[keep], 'ctrl': ctrl, 'files': files}


def make_codes(s):
    """Response codes of a system (PCA 32 of the median-centred responses, INT8), used as inputs of the other systems."""
    Y = s['Y']; M = np.nan_to_num(Y - np.nanmedian(Y, axis=0)).astype(np.float32); pca = PCA(n_components=KPC, svd_solver='randomized', random_state=38).fit(M); codes = pca.transform(M).astype(np.float32); cs = float(np.abs(codes).max() / 127)
    return {f"{s['name']}__targets": s['tg'].astype('S'), f"{s['name']}__codes_q": np.clip(np.rint(codes / cs), -127, 127).astype(np.int8), f"{s['name']}__code_scale": np.float32(cs)}


class Ctx:
    """One predicted system with one list of response sources: inputs R (catalog features + source codes and presence flags), split, metrics."""
    def __init__(self, s, feat, cross, sources):
        self.s = s; self.name = s['name']; names = feat['names'].astype(str); cidx = {g: i for i, g in enumerate(names)}; X = feat['X_full'].astype(np.float32); self.tg = s['tg']; self.Y = s['Y']; self.genes = s['genes']; self.ctrl = s['ctrl']
        idx = np.array([cidx[t] for t in self.tg]); self.gpos = {g: i for i, g in enumerate(self.genes)}; self.sources = sources; self.R, self.avail = CF.row_features(list(self.tg), sources, cross, X, idx); self.ncat = X.shape[1]
        self.final = np.array([SPLIT[t][0] == 'final' for t in self.tg]); self.dev = np.flatnonzero(~self.final); self.fin = np.flatnonzero(self.final); self.fold = np.array([SPLIT[t][1] for t in self.tg])

    def own_value(self, rows):
        v = [self.Y[i, self.gpos[self.tg[i]]] for i in rows if self.tg[i] in self.gpos and np.isfinite(self.Y[i, self.gpos[self.tg[i]]])]; return float(np.median(v)) if v else 0.

    def post(self, P, rows, own):
        if self.ctrl is not None: P = np.maximum(P + self.ctrl[None, :], 0) - self.ctrl[None, :]
        for k, i in enumerate(rows):
            j = self.gpos.get(self.tg[i])
            if j is not None: P[k, j] = own
        return P.astype(np.float32)

    def metrics(self, P, rows):
        Y = self.Y[rows]; ok = np.isfinite(Y); Y0 = np.where(ok, Y, 0); mae = np.where(ok, np.abs(Y0 - P), 0).sum(1) / ok.sum(1); zero = np.where(ok, np.abs(Y0), 0).sum(1) / ok.sum(1); sig = A.row_signal(Y, P, [self.tg[i] for i in rows], self.gpos); return mae, zero, sig
