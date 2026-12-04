"""Shared helpers: paths, hashing, atomic writes, event log, the response-free catalog feature table, and the target-specific signal."""
from pathlib import Path
import datetime, hashlib, json, os
import numpy as np

ROOT = Path(__file__).resolve().parent.parent  # training/
DATA = ROOT / 'data'
OUT = ROOT / 'runs'


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        while b := f.read(1 << 20): h.update(b)
    return h.hexdigest()


def read(p): return json.loads(Path(p).read_text(encoding='utf-8'))


def load(p):
    with np.load(p, allow_pickle=False) as z: return {k: z[k] for k in z.files}


def atomic_json(p, x):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True); t = p.with_suffix(p.suffix + '.tmp')
    with t.open('w', encoding='utf-8') as f: json.dump(x, f, ensure_ascii=False, indent=2); f.write('\n'); f.flush(); os.fsync(f.fileno())
    os.replace(t, p)


def save(p, **x):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True); t = p.with_suffix('.tmp.npz')
    with t.open('wb') as f: np.savez_compressed(f, **x); f.flush(); os.fsync(f.fileno())
    os.replace(t, p)


def event(kind, **kw):
    OUT.mkdir(parents=True, exist_ok=True)
    x = {'time': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'event': kind, **kw}
    with (OUT / 'events.jsonl').open('a', encoding='utf-8') as f: f.write(json.dumps(x, ensure_ascii=False) + '\n')
    print(json.dumps(x, ensure_ascii=False), flush=True)


def zs(X): return (X - X.mean(0)) / np.maximum(X.std(0), 1e-3)


def stage_features():
    """The 194 response-free catalog features: z-scored STRING + ESM-2 block (129) and Reactome/GO block (65), from data/catalog_features.npz
    and data/functional_features.npz (see training/README.md). Cached as data/features_pca.npz (only X_full is used by the models)."""
    p = DATA / 'features_pca.npz'; man = DATA / 'features_manifest.json'
    if p.exists() and man.exists() and read(man)['sha256'] == sha(p): return load(p)
    f = np.load(DATA / 'catalog_features.npz'); names = f['names'].astype(str)
    R4 = load(DATA / 'functional_features.npz'); assert list(R4['genes'].astype(str)) == list(names), 'catalog order mismatch'
    X = np.column_stack([zs(f['combined129']), zs(R4['R4'])]).astype(np.float32)
    save(p, names=names.astype('S'), X_full=X)
    atomic_json(man, {'sha256': sha(p), 'dim_full': int(X.shape[1]), 'responses_used': False}); return load(p)


def row_signal(Y, P, tgt, gpos):
    """Target-specific signal: per target, Pearson correlation of the predicted and observed changes after removing the mean over targets
    (columns), leaving out the target's own gene and unmeasured genes."""
    ok = np.isfinite(Y); A = P - P.mean(0); Yc = np.where(ok, Y, np.nan); B = Yc - np.nanmean(Yc, axis=0); r = np.zeros(len(Y))
    for i, t in enumerate(tgt):
        keep = ok[i].copy(); j = gpos.get(t)
        if j is not None: keep[j] = False
        a = A[i, keep].astype(np.float64); b = B[i, keep].astype(np.float64); a -= a.mean(); b -= b.mean(); d = np.sqrt((a * a).sum() * (b * b).sum())
        r[i] = (a * b).sum() / d if d > 1e-12 else 0.
    return r
