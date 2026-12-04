"""Convert the hiPSC genome-wide CRISPRi screen (Cell Genomics 2026, figshare 26819743, MIT) long table (Target x Expressed gene, lfc) to a matrix npz.
Run: python -u data_prep/hipsci_matrix.py  ->  data/external/hipsci_crispri/hipsci_lfc.npz"""
import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; D = ROOT / 'data' / 'external' / 'hipsci_crispri'; F = D / 'GenomeWideScreen_LFC_byGene.tsv.gz'


def main():
    tg = {}; gn = {}; rows = []; cols = []; vals = []
    for ch in pd.read_csv(F, sep='\t', usecols=['Target', 'Expressed_Gene_Symbol', 'lfc'], chunksize=4_000_000, dtype={'Target': str, 'Expressed_Gene_Symbol': str, 'lfc': np.float32}):
        for t in ch['Target'].unique(): tg.setdefault(t, len(tg))
        for g in ch['Expressed_Gene_Symbol'].unique(): gn.setdefault(g, len(gn))
        rows.append(ch['Target'].map(tg).values.astype(np.int32)); cols.append(ch['Expressed_Gene_Symbol'].map(gn).values.astype(np.int32)); vals.append(ch['lfc'].values)
        print(len(tg), len(gn), sum(len(r) for r in rows), flush=True)
    r = np.concatenate(rows); c = np.concatenate(cols); v = np.concatenate(vals); Y = np.full((len(tg), len(gn)), np.nan, np.float32); Y[r, c] = v
    cov = np.isfinite(Y).mean(0); keep = cov > 0.5; names = np.array(sorted(tg, key=tg.get)); genes = np.array(sorted(gn, key=gn.get))
    np.savez(D / 'hipsci_lfc.npz', targets=names, genes=genes[keep], Y=Y[:, keep]); print('saved', Y.shape, 'genes kept', int(keep.sum()), 'median coverage', float(np.median(cov)))


if __name__ == '__main__': main()
