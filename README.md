# SuperSLIM

<!-- badges: start -->
[![tests](https://github.com/DaikiKumakura/superslim/actions/workflows/ci.yml/badge.svg)](https://github.com/DaikiKumakura/superslim/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24393778.svg)](https://doi.org/10.5281/zenodo.24393778)
<!-- badges: end -->

A small predictor (NumPy only in Python, base R in R) of the **mean transcriptome response to knocking down a gene** in a fixed set of learned cell systems. The model file is about 7.5 MB; on a 12-thread Windows PC the Python package loads it in about 0.6 s, predicts one gene in about 0.1 to 0.4 ms after the first call for a system, and needs about 160 MB of memory; the base-R package takes about 3 s to load and 2.5 to 6 ms per gene (measured in [docs/BENCHMARKS.md](docs/BENCHMARKS.md)). No GPU, no PyTorch, no scikit-learn at inference time.

## Installation

**Python** (3.9 or newer; NumPy is the only dependency):

```bash
pip install git+https://github.com/DaikiKumakura/superslim.git
superslim download        # fetches the model file (SHA-256 checked) into ~/.cache/superslim
```

**R** (base R and the CRAN package `archive`; the package lives in the [`r/`](r/) folder of this repository, and its version numbers follow the Python package):

```r
install.packages("superslim", repos = c("https://daikikumakura.r-universe.dev", "https://cloud.r-project.org"))
# or the development version: pak::pak("DaikiKumakura/superslim/r")
```

## Quick start

**Python**

```python
from superslim import SuperSLIM, download_model

m = SuperSLIM.load(download_model("open-v5"))   # or SuperSLIM.load("path/to/model.npz")
m.info()                                         # systems, input genes, output genes per system
res = m.predict(["TP53", "EGFR"], line="cd4_rest")
res.values.shape                                 # (2, number of output genes)
res.top("EGFR", n=5, direction="down")           # most strongly decreased genes
m.compare("TP53")                                # the same gene in every system (each in its own output genes and units)
m.screen("cd4_rest", n=10)                       # every input gene, its 10 strongest predicted decreases
m.reverse(signature, "cd4_rest").top(10)         # knockdowns predicted to reverse a signature {gene: change}
```

**R**

```r
library(superslim)

m <- ss_load(ss_download("open-v5"))             # or ss_load("path/to/model.npz")
ss_info(m)                                       # systems, input genes, output genes per system
p <- ss_predict(m, c("TP53", "EGFR"), line = "cd4_rest")
dim(p$values)                                    # 2 and the number of output genes
ss_top(p, "EGFR", n = 5, direction = "down")     # most strongly decreased genes
ss_compare(m, "TP53")                            # the same gene in every system
ss_screen(m, "cd4_rest", n = 10)                 # every input gene, its 10 strongest predicted decreases
head(ss_reverse(m, signature, "cd4_rest"), 10)   # knockdowns predicted to reverse a signature (named numeric)
```

What the first calls return with the `open-v5` model, summarized (the same in both languages; values rounded to four decimals):

```text
systems           k562_gwps, hct116, hek293t, cd4_rest, cd4_stim8hr, cd4_stim48hr, kolf2_strong,
                  rpe1_essential, jurkat_essential, hepg2_essential
input genes       21688
output genes      k562_gwps 8248, hct116 14685, hek293t 14685, cd4_* 6089, kolf2_strong 15419,
                  rpe1_essential 8749, jurkat_essential 8882, hepg2_essential 9624
values shape      2 x 6089
top 5 down, EGFR  HSPD1 -0.2310, MYBL2 -0.2273, RRM2 -0.2253, TYMS -0.2236, CDK1 -0.2164
```

Each value is the predicted change of the mean expression of that gene when the target is knocked down
(negative: decreased). Rows of `res.values` / `p$values` are the genes you asked for, columns the output genes of
the chosen system. The first call downloads the 7.5 MB model once (SHA-256 checked) and reuses the cached file;
the same file works in Python and R, and the two return the same values (maximum difference below 1e-6).

Command line (Python package):

```bash
superslim predict --model ~/.cache/superslim/superslim_open_v5.npz --line cd4_rest --gene TP53 --gene EGFR --out out.csv
```

## Documentation

[Tutorial (Python and R)](https://daikikumakura.github.io/superslim/articles/tutorial.html) · [Usage guide](https://github.com/DaikiKumakura/superslim/blob/main/README-GUIDE.md) · [R interface](r/README.md) · [R reference](https://daikikumakura.github.io/superslim/reference/)

## Validation and limitations

- **Validation:** Evaluated held-out targets, ablations, runtime and same-split comparisons with a SLIM-style baseline. open-v5 improves six of the ten systems over open-v4 under a rule fixed in advance (K562 0.168 to 0.190, RPE1 0.481 to 0.547) and keeps the open-v4 setting for the other four.
- **Results:** The benchmarks report accuracy and runtime by system and test that the implementation reproduces the reference calculation.
- **`reverse` hit rates:** In validation with signatures measured in another cell type, the true knockdown ranked in the top 100 of 21,688 candidates 10 to 16% of the time in the essential-gene systems, 2 to 6% in K562, HCT116, HEK293T and KOLF2.1J, and about 1% in the CD4 systems; `reverse` returns these rates and warns where they are weak.
- **Limitations:** Predictions are limited to the systems in the model file; treat untested targets as hypotheses.
- **Reproduction:** [docs/BENCHMARKS.md](https://github.com/DaikiKumakura/superslim/blob/main/docs/BENCHMARKS.md); the training and evaluation code is in [`training/`](training/).

## Citation

Kumakura, D. (2026). *SuperSLIM: A compact NumPy-only predictor of transcriptome responses to gene perturbations* [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.24393778](https://doi.org/10.5281/zenodo.24393778)

Citation metadata: [CITATION.cff](CITATION.cff).

Also cite SLIM if you use its design. See the [Japanese README](README_JA.md).

## License

This project is licensed under MIT. See [LICENSE](LICENSE) for the license terms.

The model files, attached to the releases and documented in [`models/`](https://github.com/DaikiKumakura/superslim/tree/main/models), are licensed under CC BY-NC-SA 4.0. See [data license notes](docs/DATA_LICENSES.md).
