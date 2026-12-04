"""open-v5 response-free gene features (training/README.md): F_dep (DepMap 24Q4 CRISPRGeneEffect, PCA 32 + flag) and
F_reg (license-filtered OmniPath collectri + omnipath signed directed graph, truncated SVD 16 out + 16 in + flag), on the 21,688-gene catalog.
Usage (training/):  python -u src/features.py      -> data/features_v5.npz, runs/open-v5/results/data_manifest.json"""
import csv, gzip, json
import numpy as np
from sklearn.decomposition import PCA
from sklearn.utils.extmath import randomized_svd
import common as A

ROOT = A.ROOT; EXT = A.DATA / 'external'; OUT = ROOT / 'runs' / 'open-v5'
ALLOWED = {'CC BY 4.0', 'CC BY 3.0', 'CC0 1.0', 'MIT', 'BSD', 'Apache 2.0'}  # protocol: CC BY 3.0/4.0, CC0, public domain, MIT, BSD, Apache 2.0


def catalog():
    return A.stage_features()['names'].astype(str)


def symbol_maps():
    """Entrez ID -> current symbol, and synonym -> symbol (only for unambiguous synonyms)."""
    ent, syn, amb = {}, {}, set()
    with gzip.open(EXT / 'Homo_sapiens.gene_info.gz', 'rt', encoding='utf-8') as f:
        next(f)
        for line in f:
            p = line.rstrip('\n').split('\t'); ent[p[1]] = p[2]
            for s in p[4].split('|'):
                if s == '-': continue
                if s in syn and syn[s] != p[2]: amb.add(s)
                syn[s] = p[2]
    for s in amb: syn.pop(s, None)
    return ent, syn


def f_dep(names):
    path = EXT / 'depmap' / 'CRISPRGeneEffect.csv'; ent, syn = symbol_maps(); cidx = {g: i for i, g in enumerate(names)}
    cur2cat = {}  # current symbol -> catalog symbol, for catalog genes listed under an older symbol
    for g in names:
        if g in syn and syn[g] not in cidx: cur2cat.setdefault(syn[g], g)
    with open(path, encoding='utf-8') as f:
        rd = csv.reader(f); head = next(rd); rows = [r for r in rd]
    M = np.array([[float(x) if x not in ('', 'NA') else np.nan for x in r[1:]] for r in rows], np.float64)  # cell lines x genes
    col = {}; how = {'symbol': 0, 'entrez': 0, 'old_catalog_symbol': 0, 'unmapped': 0}
    for j, h in enumerate(head[1:]):
        sym, _, e = h.partition(' ('); e = e.rstrip(')')
        if sym in cidx: g = sym; how['symbol'] += 1
        elif ent.get(e) in cidx: g = ent[e]; how['entrez'] += 1
        elif ent.get(e, sym) in cur2cat: g = cur2cat[ent.get(e, sym)]; how['old_catalog_symbol'] += 1
        else: how['unmapped'] += 1; continue
        col.setdefault(g, j)  # first column wins if two map to one gene
    G = M.T  # genes x lines
    mu = np.nanmean(G, axis=1, keepdims=True); G = np.where(np.isfinite(G), G, mu)
    G = (G - G.mean(0)) / np.maximum(G.std(0), 1e-6)  # standardize each cell line
    genes = sorted(col, key=lambda g: cidx[g]); rows_ = np.array([col[g] for g in genes])
    Z = PCA(n_components=32, svd_solver='full', random_state=37).fit_transform(G[rows_]).astype(np.float32)
    F = np.zeros((len(names), 33), np.float32)
    for k, g in enumerate(genes): F[cidx[g], :32] = Z[k]; F[cidx[g], 32] = 1
    return F, {'file': str(path.relative_to(ROOT)), 'sha256': A.sha(path), 'cell_lines': int(M.shape[0]), 'gene_columns': int(M.shape[1]), 'mapping': how, 'catalog_genes_covered': int(len(genes))}


def f_reg(names):
    res = json.load(open(EXT / 'omnipath' / 'resources.json', encoding='utf-8')); low = {k.lower(): ((v.get('license') or {}).get('name')) for k, v in res.items()}
    cidx = {g: i for i, g in enumerate(names)}; n = len(names); edges = {}; used = {}; kept = {}; total = {}
    for ds in ('collectri', 'omnipath'):
        p = EXT / 'omnipath' / f'{ds}.tsv'; total[ds] = kept[ds] = 0
        for r in csv.DictReader(open(p, encoding='utf-8'), delimiter='\t'):
            total[ds] += 1; ok = sorted({s.split('_')[0] for s in r['sources'].split(';') if low.get(s.split('_')[0].lower()) in ALLOWED})
            if not ok: continue
            kept[ds] += 1
            for s in ok: used[s] = low[s.lower()]
            st, inh = r['is_stimulation'] == 'True', r['is_inhibition'] == 'True'; w = 1. if st and not inh else (-1. if inh and not st else .5)
            for a in r['source_genesymbol'].split('_'):
                for b in r['target_genesymbol'].split('_'):
                    if a in cidx and b in cidx and a != b: edges[(cidx[a], cidx[b])] = w
    from scipy.sparse import csr_matrix
    ij = np.array(list(edges.keys())); Adj = csr_matrix((np.array(list(edges.values()), np.float32), (ij[:, 0], ij[:, 1])), shape=(n, n))
    U, S, _ = randomized_svd(Adj, n_components=16, n_iter=7, random_state=37); Ut, St, _ = randomized_svd(Adj.T.tocsr(), n_components=16, n_iter=7, random_state=37)
    F = np.zeros((n, 33), np.float32); F[:, :16] = U * S; F[:, 16:32] = Ut * St
    present = np.zeros(n, bool); present[ij[:, 0]] = True; present[ij[:, 1]] = True; F[~present, :32] = 0; F[:, 32] = present
    files = {ds: {'file': f'data/external/omnipath/{ds}.tsv', 'sha256': A.sha(EXT / 'omnipath' / f'{ds}.tsv'), 'rows': total[ds], 'rows_kept': kept[ds]} for ds in total}
    return F, {'files': files, 'resources_sha256': A.sha(EXT / 'omnipath' / 'resources.json'), 'retrieved_at': (EXT / 'omnipath' / 'retrieved_at.txt').read_text().strip(), 'allowed_licenses': sorted(ALLOWED), 'resources_used': dict(sorted(used.items())), 'edges_on_catalog': int(len(edges)), 'catalog_genes_covered': int(present.sum())}


if __name__ == '__main__':
    names = catalog(); Fd, md = f_dep(names); Fr, mr = f_reg(names)
    A.save(A.DATA / 'features_v5.npz', names=names.astype('S'), F_dep=Fd, F_reg=Fr)
    man = {'responses_used': False, 'depmap': md, 'regulatory': mr, 'output': 'data/features_v5.npz', 'output_sha256': A.sha(A.DATA / 'features_v5.npz')}
    A.atomic_json(OUT / 'results' / 'data_manifest.json', man); print(json.dumps({k: (v if k != 'regulatory' else {kk: vv for kk, vv in v.items() if kk != 'resources_used'}) for k, v in man.items()}, ensure_ascii=False, indent=1))
