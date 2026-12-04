"""Write Python predictions of the released model for a few genes in every system (read by the R tests in CI).
Run from the repository root:  python r/tools/make_real_golden.py [model.npz]   (default: download_model())"""
import sys
from pathlib import Path
import numpy as np
from superslim import SuperSLIM, download_model

path = sys.argv[1] if len(sys.argv) > 1 else str(download_model())
m = SuperSLIM.load(path); genes = ["TP53", "EGFR", "MYC", "KRAS"]
out = {"genes": np.array(genes)}
for line in m.lines: out[line] = m.predict(genes, line).values.astype(np.float64)
cand = m.genes()[::400]  # 55 candidate genes spread over the catalog
sc = m.screen("cd4_rest", cand, n=10)
out["screen_genes"] = np.array(cand); out["screen_hits"] = sc.hits.astype(str); out["screen_values"] = sc.values.astype(np.float64)
lg = [str(g) for g in m.output_genes("cd4_rest")]; sig = m.predict(["MYC"], "cd4_rest").values[0].astype(np.float64)
r = m.reverse({g: -float(v) for g, v in zip(lg, sig)}, "cd4_rest", cand)
out["reverse_signature"] = -sig; out["reverse_genes"] = np.array(r.genes); out["reverse_scores"] = r.scores.astype(np.float64)
dest = Path(__file__).resolve().parents[1] / "tests" / "testthat" / "fixtures" / "golden_real.npz"
np.savez_compressed(dest, **out); print(path)
