"""Command line: ``superslim download | info|lines|genes|predict|screen|reverse --model FILE.npz``."""
from __future__ import annotations

import argparse
import csv
import sys

import numpy as np

from . import __version__
from .model import SuperSLIM


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="superslim", description="Predict mean transcriptome responses to gene perturbations in learned cell systems.")
    ap.add_argument("--version", action="version", version=f"superslim {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    dl = sub.add_parser("download", help="download a released model file (SHA-256 checked)")
    dl.add_argument("--name", default="open-v5")
    dl.add_argument("--dest", help="folder (default: ~/.cache/superslim or $SUPERSLIM_HOME)")
    for name in ("info", "lines", "genes", "predict", "screen", "reverse"):
        sp = sub.add_parser(name)
        sp.add_argument("--model", required=True, help="path to a SuperSLIM .npz model file")
    sp = sub.choices["predict"]
    sp.add_argument("--line", required=True)
    sp.add_argument("--gene", action="append", default=[], help="input gene symbol (repeat for several genes)")
    sp.add_argument("--genes-file", help="text file with one gene symbol per line")
    sp.add_argument("--out", default="prediction.csv", help="CSV output (wide: one row per output gene, one column per input gene)")
    sc = sub.choices["screen"]
    sc.add_argument("--line", required=True)
    sc.add_argument("--genes-file", help="input genes, one per line (default: every input gene)")
    sc.add_argument("--n", type=int, default=20, help="strongest changes kept per input gene")
    sc.add_argument("--direction", choices=["down", "up"], default="down")
    sc.add_argument("--include-self", action="store_true", help="keep the perturbed gene itself among the hits")
    sc.add_argument("--out", default="screen.csv", help="CSV output (long: input_gene, rank, output_gene, change)")
    rv = sub.choices["reverse"]
    rv.add_argument("--line", required=True)
    rv.add_argument("--signature", required=True, help="CSV with a header and two columns: output gene, change")
    rv.add_argument("--mode", choices=["reverse", "mimic"], default="reverse")
    rv.add_argument("--min-genes", type=int, default=10, help="minimum number of signature genes that must be output genes")
    rv.add_argument("--raw", action="store_true", help="score raw predictions (default: subtract the background response first)")
    rv.add_argument("--genes-file", help="candidate input genes, one per line (default: every input gene)")
    rv.add_argument("--out", default="reverse.csv", help="CSV output (rank, input_gene, score, hit_rate), all candidates")
    a = ap.parse_args(argv)
    if a.cmd == "download":
        from .hub import download_model

        print(download_model(a.name, a.dest))
        return 0
    m = SuperSLIM.load(a.model)
    if a.cmd == "info":
        for k, v in m.info().items():
            print(f"{k}: {v}")
        return 0
    if a.cmd == "lines":
        print("\n".join(m.lines))
        return 0
    if a.cmd == "genes":
        print("\n".join(m.genes()))
        return 0
    if a.cmd == "screen":
        genes = [x.strip() for x in open(a.genes_file, encoding="utf-8") if x.strip()] if a.genes_file else None
        res = m.screen(a.line, genes, n=a.n, direction=a.direction, include_self=a.include_self)
        with open(a.out, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["input_gene", "rank", "output_gene", "change"])
            for g, k, o, v in res.rows():
                w.writerow([g, k, o, f"{v:.6g}"])
        print(f"saved {a.out}: {len(res.genes)} input genes x {res.hits.shape[1]} hits ({a.line}, {a.direction})")
        return 0
    if a.cmd == "reverse":
        with open(a.signature, encoding="utf-8") as f:
            rd = csv.reader(f)
            next(rd)
            sig = {r[0]: float(r[1]) for r in rd if len(r) >= 2 and r[1].strip()}
        genes = [x.strip() for x in open(a.genes_file, encoding="utf-8") if x.strip()] if a.genes_file else None
        res = m.reverse(sig, a.line, genes, mode=a.mode, specific=not a.raw, min_genes=a.min_genes)
        with open(a.out, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["rank", "input_gene", "score", "hit_rate"])
            hr = res.hit_rates if res.hit_rates is not None else [float("nan")] * len(res.genes)
            for k, (g, v, h) in enumerate(zip(res.genes, res.scores, hr), 1):
                w.writerow([k, g, f"{v:.6g}", "" if not np.isfinite(h) else f"{h:.4f}"])
        print(f"saved {a.out}: {len(res.genes)} candidates, {res.n_signature_genes} signature genes used ({a.line}, {a.mode})")
        return 0
    genes = list(a.gene)
    if a.genes_file:
        genes += [x.strip() for x in open(a.genes_file, encoding="utf-8") if x.strip()]
    if not genes:
        print("give --gene or --genes-file", file=sys.stderr)
        return 2
    res = m.predict(genes, a.line)
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["output_gene"] + genes)
        for j, g in enumerate(res.output_genes):
            w.writerow([g] + [f"{res.values[i, j]:.6g}" for i in range(len(genes))])
    print(f"saved {a.out}: {len(res.output_genes)} output genes x {len(genes)} input genes ({a.line})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
