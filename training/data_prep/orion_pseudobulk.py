"""Stream X-Atlas/Orion (HCT116, HEK293T; Hugging Face parquet, CC BY-NC-SA 4.0) into per-target batch-adjusted deltas of log1p(CP10k) vs the same-batch non-targeting cells.
Each parquet file is one GEM batch; it is downloaded, processed and deleted. Usage (from the repo root):
  python -u data_prep/orion_pseudobulk.py genes                 # choose the fixed output gene subset
  python -u data_prep/orion_pseudobulk.py run HCT116 0 2        # worker 0 of 2 for HCT116 (resumable)
  python -u data_prep/orion_pseudobulk.py merge HCT116          # merge worker checkpoints -> data/external/orion/orion_HCT116_delta.npz"""
import json, subprocess, sys, time
from pathlib import Path
import numpy as np
import pyarrow.parquet as pq
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / 'data' / 'external' / 'orion'; TMP = ROOT / 'data' / 'cache_tmp' / 'orion'; HF = 'Xaira-Therapeutics/X-Atlas-Orion'; NTC = 'Non-Targeting'; NTOK = 38606; NT_MAX = 20000


def files(line):
    p = D / f'files_{line}.json'
    if p.exists(): return json.load(open(p))
    import urllib.request
    d = json.load(urllib.request.urlopen(f'https://huggingface.co/api/datasets/{HF}?blobs=true')); f = sorted(s['rfilename'] for s in d['siblings'] if s['rfilename'].startswith(f'data/{line}_')); json.dump(f, open(p, 'w')); return f


def fetch(rel):
    TMP.mkdir(parents=True, exist_ok=True); out = TMP / Path(rel).name
    for k in range(6):
        r = subprocess.run(['curl', '-sL', '-f', '--retry', '3', '-o', str(out), f'https://huggingface.co/datasets/{HF}/resolve/main/{rel}'])
        if r.returncode == 0 and out.exists() and out.stat().st_size > 1e6: return out
        time.sleep(5)
    raise RuntimeError('download failed ' + rel)


def load_cells(path, sub=None):
    f = pq.ParquetFile(path); t = f.read(columns=['gene_token_id', 'gene_expression', 'gene_target', 'pass_guide_filter'])
    ok = np.asarray(t.column('pass_guide_filter').to_numpy()) == 1; tok = t.column('gene_token_id').combine_chunks(); val = t.column('gene_expression').combine_chunks(); off = tok.offsets.to_numpy(); n = len(off) - 1
    X = sp.csr_matrix((val.values.to_numpy().astype(np.float32), tok.values.to_numpy().astype(np.int32), off.astype(np.int64)), shape=(n, NTOK)); tot = np.asarray(X.sum(1)).ravel(); X = sp.diags((1e4 / np.maximum(tot, 1)).astype(np.float32)) @ X; X.data = np.log1p(X.data)
    tg = np.array(t.column('gene_target').to_pylist()); X = X[ok]; tg = tg[ok]
    return (X if sub is None else X[:, sub]), tg


def choose_genes():
    sels = []
    for line in ('HCT116', 'HEK293T'):
        p = fetch(files(line)[0]); X, tg = load_cells(p); m = np.asarray(X[tg == NTC].mean(0)).ravel(); sels.append(m >= 0.02); p.unlink()
    sub = np.flatnonzero(sels[0] | sels[1]); np.save(D / 'orion_gene_subset.npy', sub); print('subset', len(sub))


def run(line, wid, nw):
    sub = np.load(D / 'orion_gene_subset.npy'); G = len(sub); fl = files(line); mine = [f for i, f in enumerate(fl) if i % nw == wid]; ck = D / f'ck_{line}_{wid}.npz'; done = set(); tindex = {}
    acc = np.zeros((NT_MAX, G), np.float32); n_t = np.zeros(NT_MAX, np.int64); ntc_sum = np.zeros(G, np.float64); ntc_n = 0
    if ck.exists():
        z = np.load(ck, allow_pickle=True); acc = z['acc']; n_t = z['n_t']; ntc_sum = z['ntc_sum']; ntc_n = int(z['ntc_n']); done = set(z['done'].tolist()); tindex = json.loads(str(z['tindex']))
    for q in D.glob(f'ck_{line}_*.npz'):  # files already accumulated by any other worker are never repeated (no double counting)
        if q != ck: mine = [f for f in mine if f not in set(np.load(q, allow_pickle=True)['done'].tolist())]
    print(f'{line} worker {wid}: {len(mine)} files, {len(done)} done', flush=True); t0 = time.time()
    for k, rel in enumerate(mine):
        if rel in done: continue
        p = fetch(rel); X, tg = load_cells(p, sub); isn = tg == NTC
        if isn.sum() < 50: print('skip (few NTC)', rel, flush=True); p.unlink(); done.add(rel); continue
        ntc = np.asarray(X[isn].mean(0)).ravel(); ntc_sum += ntc * isn.sum(); ntc_n += int(isn.sum()); keep = ~isn; X = X[keep]; tg = tg[keep]; ut, inv = np.unique(tg, return_inverse=True)
        for t in ut:
            if t not in tindex: tindex[t] = len(tindex)
        gi = np.array([tindex[t] for t in ut]); M = sp.csr_matrix((np.ones(len(inv), np.float32), (inv, np.arange(len(inv)))), shape=(len(ut), len(inv))); S = (M @ X).toarray(); cnt = np.bincount(inv, minlength=len(ut))
        acc[gi] += S - cnt[:, None] * ntc[None, :].astype(np.float32); n_t[gi] += cnt; done.add(rel); p.unlink()
        print(f'{rel} done ({len(done)}/{len(mine)}) targets {len(tindex)} {time.time() - t0:.0f}s', flush=True)
        if len(done) % 8 == 0 or len(done) == len(mine): np.savez(ck, acc=acc, n_t=n_t, ntc_sum=ntc_sum, ntc_n=ntc_n, done=np.array(sorted(done)), tindex=json.dumps(tindex))
    np.savez(ck, acc=acc, n_t=n_t, ntc_sum=ntc_sum, ntc_n=ntc_n, done=np.array(sorted(done)), tindex=json.dumps(tindex)); print('worker finished', flush=True)


def merge(line):
    sub = np.load(D / 'orion_gene_subset.npy'); gm = __import__('pyarrow.parquet', fromlist=['x']).read_table(D / 'gene_metadata.parquet').to_pandas().set_index('gene_token_id'); names = gm.loc[sub, 'gene_name'].astype(str).values
    cks = sorted(D.glob(f'ck_{line}_*.npz')); tindex_all = {}
    for ckp in cks:  # pass 1: union of targets (small arrays only)
        z = np.load(ckp, allow_pickle=True)
        for t in json.loads(str(z['tindex'])):
            if t not in tindex_all: tindex_all[t] = len(tindex_all)
    tot = np.zeros((len(tindex_all), len(sub)), np.float32); n_tot = np.zeros(len(tindex_all), np.int64); ntc_sum = 0; ntc_n = 0
    for ckp in cks:  # pass 2: add each checkpoint (float32, memory-safe)
        z = np.load(ckp, allow_pickle=True); ti = json.loads(str(z['tindex'])); acc = z['acc']; n_t = z['n_t']
        for t, i in ti.items(): j = tindex_all[t]; tot[j] += acc[i]; n_tot[j] += n_t[i]
        ntc_sum = ntc_sum + z['ntc_sum']; ntc_n += int(z['ntc_n']); del acc
    targets = np.array(sorted(tindex_all, key=tindex_all.get)); keep = n_tot >= 50; Y = (tot[keep] / np.maximum(n_tot[keep], 1)[:, None]).astype(np.float32)
    np.savez(D / f'orion_{line}_delta.npz', targets=targets[keep], genes=names, Y=Y, n_cells=n_tot[keep], ntc_mean=(ntc_sum / max(ntc_n, 1)).astype(np.float32)); print('saved', int(keep.sum()), 'targets of', len(targets), 'genes', len(sub))


if __name__ == '__main__':
    D.mkdir(parents=True, exist_ok=True); a = sys.argv[1:]
    if a[0] == 'genes': choose_genes()
    elif a[0] == 'run': run(a[1], int(a[2]), int(a[3]))
    elif a[0] == 'merge': merge(a[1])
