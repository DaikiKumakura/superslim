"""Regenerate the synthetic model and golden values used by the R tests from the Python package of this repository.
Run from the repository root:  python r/tools/make_fixtures.py"""
import csv, sys
from pathlib import Path
import numpy as np
root = Path(__file__).resolve().parents[2]; sys.path[:0] = [str(root / "src"), str(root / "tests")]
from test_model import make_open
from superslim import SuperSLIM
fx = root / "r" / "tests" / "testthat" / "fixtures"; fx.mkdir(parents=True, exist_ok=True)
np.savez_compressed(fx / "synthetic_open.npz", **make_open(0))
m = SuperSLIM.load(str(fx / "synthetic_open.npz")); genes = ["G0", "G1", "G5", "G19"]; r = m.predict(genes, "sysa")
with open(fx / "golden_sysa.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gene"] + list(r.output_genes))
    for g, row in zip(genes, r.values): w.writerow([g] + [repr(float(x)) for x in row])
print("wrote", fx)
s = m.screen("sysa", n=4)  # strongest decreases of every input gene, own gene left out
with open(fx / "golden_screen.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gene", "rank", "output_gene", "change"])
    for g, k, o, v in s.rows(): w.writerow([g, k, o, repr(v)])
lg = [str(x) for x in m.output_genes("sysa")]; sig = {g: float(v) for g, v in zip(lg, np.linspace(-1, 1, len(lg)) ** 3)}
with open(fx / "golden_reverse.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["specific", "gene", "score"])
    for spec in (True, False):
        r = m.reverse(sig, "sysa", specific=spec, min_genes=5)
        for g, v in zip(r.genes, r.scores): w.writerow([spec, g, repr(float(v))])
with open(fx / "signature_sysa.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gene", "change"])
    for g, v in sig.items(): w.writerow([g, repr(v)])
print("wrote screen and reverse golden values")
