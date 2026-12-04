# Changelog

## 1.1.0
- `reverse` now says how far to trust a rank. With a released model (loaded from its file, all input genes as candidates, default `specific`), Python `Ranking.hit_rates` and the R column `hit_rate` give, for each rank k, how often in validation a held-out knockdown ranked within the top k when its response measured in another cell type was the signature. The command `superslim reverse` writes them as a fourth column. Within the top 100 (chance 0.46%) the rate is 10 to 16% in the essential-gene systems, 6% in K562, 2 to 3% in HCT116, HEK293T and KOLF2.1J, and about 1% in the CD4 systems (table in `docs/BENCHMARKS.md`).
- `reverse` warns for systems where the rates are experimental (HCT116, HEK293T, CD4 8 h: the table overestimated the held-out rate) or where a signature from another cell type is barely better than chance (the three CD4 systems).
- `SuperSLIM.load` and `ss_load` record the SHA-256 of the model file to pick its table (R needs R 4.5.0 or the `digest` package for this; otherwise `hit_rate` is `NA`).
- No change to the predictions, the scores or the models; the default model stays `open-v5`.

## 1.0.1
- Test-only fixes made after 1.0.0 was tagged: `screen` and `reverse` values are compared with a 1e-6 tolerance (BLAS rounding differs on macOS), and the R tests compare `ss_reverse()` scores gene by gene (tied genes may swap order). The R help example of `ss_screen()` has shorter lines.
- No change to the computations or to the models; the default model stays `open-v5`.

## 1.0.0
- Default model is now `open-v5` (7.5 MB, same ten systems, same file format). It adds two kinds of response-free gene knowledge, DepMap 24Q4 CRISPR gene effects (CC BY 4.0) and a signed regulatory and signalling network from OmniPath (openly licensed source databases only), lets a system use the responses of every other system, and allows a larger response basis. Under a rule fixed before the evaluation, six systems took the new setting because it improved their held-out signal (K562 0.168 to 0.190, HCT116 0.086 to 0.095, CD4 8 h 0.555 to 0.556, RPE1 0.481 to 0.547, Jurkat 0.369 to 0.419, HepG2 0.420 to 0.462); HEK293T, CD4 rest, CD4 48 h and KOLF2.1J keep the open-v4 setting (predictions within 1e-6 of open-v4). `open-v2` to `open-v4` stay available.
- New `screen` (Python `SuperSLIM.screen`, R `ss_screen`, command `superslim screen`): predicts many knockdowns (by default every input gene) in chunks and keeps the strongest changes per gene or the changes of chosen output genes; memory grows with the chunk size only.
- New `reverse` (Python `SuperSLIM.reverse`, R `ss_reverse`, command `superslim reverse`): ranks knockdowns by the correlation of their predicted change with a given signature, to reverse or to mimic it; by default the average predicted response is subtracted first. The rankings are hypotheses.
- Faster prediction: decoded system parameters are cached per model, so a call after the first one for a system takes about 0.1 to 0.4 ms per gene in Python (was 0.5 to 2 ms) and about 2.5 to 6 ms in R (was 5 to 8 ms). Outputs are unchanged.
- The training and evaluation code of open-v5, the fixed gene split and the list of inputs (with SHA-256) are published in `training/`; the data are not included.
- Python and R share the version number; R returns the same values as Python (maximum difference below 1e-6), including `screen` and `reverse`.

## 0.8.1
- Documentation in Python and R throughout: the README, the Japanese README, the usage guide, the model README and the tutorial now show every step in both languages; the tutorial (https://daikikumakura.github.io/superslim/articles/tutorial.html) lists the output of each call in both. The guide has a table of the corresponding functions.
- Adds an R runtime benchmark (`benchmarks/bench_runtime.R`) and its results to `docs/BENCHMARKS.md`.
- No change to the code or to the models; the default model stays `open-v4`.

## 0.8.0
- Default model is now `open-v4`: adds three predicted systems from essential-gene Perturb-seq screens (`rpe1_essential`, `jurkat_essential`, `hepg2_essential`; essential genes only). The seven earlier systems are unchanged; `open-v2` and `open-v3` stay available. Python and R (`r/`) share the version number.
- The separate `superslim-models` repository is merged into this one: its documentation (model card, attribution, provenance, evaluation, licence) is in `models/`, and the model files (`open-v2`, `open-v3`, `open-v4`) are attached to the GitHub releases of this repository, so `download_model` now fetches from here. Versions 0.7.0 and earlier point to the removed `superslim-models` repository and can no longer download models; upgrade to 0.8.0. The archived model records (DOI 10.5281/zenodo.24395561) stay valid.

## 0.7.0
- Adds the R interface (`r/`, base R, same predictions as the Python package; `pak::pak("DaikiKumakura/superslim/r")`). Version numbers of the two packages are kept equal. CI runs the R checks with golden values regenerated from the Python code. No change to the Python API.

## 0.6.0
- Default model is now `open-v3`: adds the KOLF2.1J iPSC system `kolf2_strong` (strong-effect targets only). The six earlier systems are unchanged. `open-v2` stays available.

## 0.5.0
- Default model is now `open-v2` (the K562 system is rebuilt directly from the genome-wide screen; signals change by at most 0.005). `open-v1` is no longer listed; the file stays available in the models release 1.0.1.

## 0.4.0
- First release: Python API (`SuperSLIM`, `Prediction`), command line (`superslim`), model download with a SHA-256 check (`download_model`, `superslim download`), runtime benchmark, benchmark document, and continuous integration on Linux, Windows and macOS.
