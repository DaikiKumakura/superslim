# SuperSLIM guide

[![tests](https://github.com/DaikiKumakura/superslim/actions/workflows/ci.yml/badge.svg)](https://github.com/DaikiKumakura/superslim/actions/workflows/ci.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24393778.svg)](https://doi.org/10.5281/zenodo.24393778)

A small predictor (NumPy only in Python, base R in R) of the **mean transcriptome response to knocking down a gene** in a fixed set of learned cell systems. The model file is about 7.5 MB; on a 12-thread Windows PC the Python package loads it in about 0.6 s, predicts one gene in about 0.1 to 0.4 ms after the first call for a system, and needs about 160 MB of memory; the base-R package takes about 3 s to load and 2.5 to 6 ms per gene (measured in [docs/BENCHMARKS.md](docs/BENCHMARKS.md)). No GPU, no PyTorch, no scikit-learn at inference time.

SuperSLIM is a compact descendant of [SLIM](https://github.com/RasmussenLab/SLIM) (Rasmussen Lab, MIT licence). It keeps SLIM's idea (a low-rank map from gene knowledge to responses) and changes three things: it adds catalog features (STRING, ESM-2, Reactome, GO and, from open-v5, DepMap gene effects and a regulatory network) next to the STRING embedding, it uses **the responses of the same gene in the other systems** as input, and it predicts a 16- to 48-dimensional latent response with a ridge-linear map mixed with a small INT8 MLP. SuperSLIM is an independent project and is **not affiliated with the SLIM authors**.

<a id="install"></a>

## Installation

**Python** (3.9 or newer; NumPy only):

```bash
pip install git+https://github.com/DaikiKumakura/superslim.git
superslim download        # fetches the model file (SHA-256 checked) into ~/.cache/superslim
```

**R** (base R plus the CRAN package `archive`, which reads the compressed model file):

```r
install.packages("superslim", repos = c("https://daikikumakura.r-universe.dev", "https://cloud.r-project.org"))
# or the development version: pak::pak("DaikiKumakura/superslim/r")
```

<a id="use"></a>

## Quick start

**Python**

```python
from superslim import SuperSLIM, download_model

m = SuperSLIM.load(download_model("open-v5"))   # or SuperSLIM.load("path/to/model.npz")
m.info()                                         # systems, input genes, output genes per system
res = m.predict(["TP53", "EGFR"], line="cd4_rest")
res.values.shape                                 # (2, number of output genes)
res.top("EGFR", n=10, direction="down")          # most strongly decreased genes
m.compare("TP53")                                # the same gene in every system (each in its own output genes and units)
```

**R**

```r
library(superslim)

m <- ss_load(ss_download("open-v5"))             # or ss_load("path/to/model.npz")
ss_info(m)                                       # systems, input genes, output genes per system
p <- ss_predict(m, c("TP53", "EGFR"), line = "cd4_rest")
dim(p$values)                                    # 2 and the number of output genes
ss_top(p, "EGFR", n = 10, direction = "down")    # most strongly decreased genes
ss_compare(m, "TP53")                            # the same gene in every system
```

**Command line** (Python package):

```bash
superslim info    --model ~/.cache/superslim/superslim_open_v5.npz
superslim predict --model ~/.cache/superslim/superslim_open_v5.npz --line cd4_rest --gene TP53 --gene EGFR --out out.csv
```

The functions correspond one to one:

| Task | Python | R |
|---|---|---|
| List and download released models | `MODELS`, `download_model("open-v5")` | `ss_models()`, `ss_download("open-v5")` |
| Load a model file | `SuperSLIM.load(path)` | `ss_load(path)` |
| Systems, input genes, output genes | `m.lines`, `m.genes()`, `m.output_genes(line)`, `m.info()` | `ss_lines(m)`, `ss_genes(m)`, `ss_output_genes(m, line)`, `ss_info(m)` |
| Predict | `m.predict(genes, line)` → `.values`, `.genes`, `.output_genes` | `ss_predict(m, genes, line)` → `$values` (rows: genes, columns: output genes) |
| Strongest changes | `res.top(gene, n, direction)` | `ss_top(p, gene, n, direction)` |
| One gene in every system | `m.compare(gene)` | `ss_compare(m, gene)` |
| Many knockdowns at once (strongest changes, or chosen output genes) | `m.screen(line, genes, n, direction, output_genes)` → `.rows()`, `.hits`, `.values` | `ss_screen(m, line, genes, n, direction, output_genes)` → data frame `gene, rank, output_gene, change` |
| Knockdowns that reverse or mimic a signature | `m.reverse(signature_dict, line, mode)` → `.top(n)`, `.genes`, `.scores`, `.hit_rates` | `ss_reverse(m, signature_named_vector, line, mode)` → data frame `gene, score, hit_rate` |

Output unit: change of the mean expression versus control cells (log1p counts per 10,000 for most systems). Expression (control + change) is floored at zero, and the perturbed gene itself is set to a constant. The two packages read the same file and return the same values (maximum difference below 1e-6 on the released model). A step-by-step [tutorial in Python and R](https://daikikumakura.github.io/superslim/articles/tutorial.html) shows the output of every call.

**How far to trust a `reverse` rank.** With a released model, `reverse` also returns a hit rate per rank: in validation, how often a held-out knockdown ranked within the top k when its response measured in another cell type was the signature. Within the top 100 of 21,688 candidates (chance 0.46%), this happened 10 to 16% of the time in the RPE1, HepG2 and Jurkat essential-gene systems, 6% in K562, 2 to 3% in HCT116, HEK293T and KOLF2.1J, and about 1% in the three CD4+ T cell systems. A warning is given for HCT116, HEK293T and CD4 8 h (rates experimental) and for the CD4 systems (signatures from another cell type barely better than chance). Details: [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

## Documentation

[Model files](#the-model-file) · [Benchmarks](docs/BENCHMARKS.md) · [日本語](README_JA.md)

## The model file

The model file `superslim_open_v5.npz` (attached to the releases; documented in [`models/`](https://github.com/DaikiKumakura/superslim/tree/main/models); archived as [DOI 10.5281/zenodo.24395561](https://doi.org/10.5281/zenodo.24395561)) covers K562 (genome-wide), HCT116, HEK293T, primary CD4+ T cells (rest, 8 h and 48 h stimulation) and KOLF2.1J iPSC (strong-effect targets) and RPE1, Jurkat and HepG2 (essential genes), trained only on data with verified terms and shared under **CC BY-NC-SA 4.0** (non-commercial). **Only the systems in a model file are predicted; there is no transfer to unseen cell lines or states.** Inputs are the 21,688 catalog genes. The model card there lists the validation on held-out genes and the limits.

The R interface in [`r/`](r/README.md) gives the same predictions; CI checks it against golden values regenerated from the Python code of the same commit, and against the released model on fixed genes.

## Tests and benchmarks

**Python**

```bash
pytest                                                 # synthetic model, no data needed
python benchmarks/bench_runtime.py --model model.npz   # load time, latency, throughput, memory, determinism
```

**R** (from the `r/` folder)

```r
devtools::test()                                       # synthetic model with golden values from the Python code
Sys.setenv(SUPERSLIM_MODEL = "path/to/superslim_open_v5.npz"); devtools::test()   # adds the comparison with Python on the released model
```

## Roadmap

- A PyPI release (the publishing workflow is prepared; it needs a PyPI account setting).
- More systems as further data with verified terms become available.

<a id="evidence"></a>

## Validation and limitations

[docs/BENCHMARKS.md](docs/BENCHMARKS.md) reports held-out accuracy, how the open-v5 settings were chosen and tested against open-v4, ablation, learning curve, coverage, a same-split comparison with a SLIM-style baseline, runtime and correctness. The training and evaluation code, the fixed gene split and the list of inputs are in [`training/`](training/README.md). Treat predictions for genes that were not training targets, and `screen` or `reverse` rankings, as hypotheses.

## Citation

Kumakura, D. (2026). *SuperSLIM: A compact NumPy-only predictor of transcriptome responses to gene perturbations* [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.24393778](https://doi.org/10.5281/zenodo.24393778)

Citation metadata: [CITATION.cff](CITATION.cff).

Also cite SLIM if you use its design. See the [Japanese README](README_JA.md).

## License

This project is licensed under MIT. See [LICENSE](LICENSE) for the license terms.

The separately distributed [model files](https://github.com/DaikiKumakura/superslim/tree/main/models) are licensed under CC BY-NC-SA 4.0. See [data license notes](docs/DATA_LICENSES.md).
