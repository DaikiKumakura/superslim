# superslim 1.1.0

* `ss_reverse()` adds a column `hit_rate`: for a released model, how often in validation a held-out knockdown ranked within the top k when its response measured in another cell type was the signature (`NA` for other models, a subset of candidates or `specific = FALSE`).
* `ss_reverse()` warns for systems where these rates are experimental (HCT116, HEK293T, CD4 8 h) or barely better than chance with signatures from another cell type (CD4).
* `ss_load()` records the SHA-256 of the model file (needs R >= 4.5.0 or 'digest'). Predictions and scores are unchanged.

# superslim 1.0.1

* Test-only fixes: `ss_reverse()` scores are compared with Python gene by gene (tied genes may swap order); shorter lines in the `ss_screen()` example.
* No change to the computations or to the models.

# superslim 1.0.0

* Default model is now `open-v5` (six of the ten systems improved under a rule fixed in advance; the other four keep the open-v4 setting). `open-v2` to `open-v4` stay available.
* New `ss_screen()`: predicts many knockdowns in chunks and returns the strongest changes per gene (long data frame) or the changes of chosen output genes.
* New `ss_reverse()`: ranks knockdowns by the correlation of their predicted change with a signature (named numeric vector), to reverse or mimic it.
* Faster `ss_predict()`: decoded system parameters are cached in the model object; outputs are unchanged.
* Values equal the Python package (maximum difference below 1e-6; 1e-5 for `ss_reverse()` scores).

# superslim 0.8.1

* The tutorial now shows each step in R and in Python side by side, with the output of both.
* Adds an R runtime benchmark (`benchmarks/bench_runtime.R` in the repository); results are in `docs/BENCHMARKS.md`.
* No change to the code or to the models.

# superslim 0.8.0

* Default model is now `open-v4` (ten systems, adds `rpe1_essential`, `jurkat_essential`, `hepg2_essential`); `open-v2` and `open-v3` stay available. Version numbers follow the Python package.
* Model files are now downloaded from the releases of this repository; versions 0.7.0 and earlier pointed to the removed `superslim-models` repository and can no longer download models.

# superslim 0.7.0

* First release of the R interface, now developed in the same repository as the Python package (`r/`); version numbers follow the Python package.
* `ss_load()`, `ss_predict()`, `ss_top()`, `ss_compare()`, `ss_lines()`, `ss_genes()`, `ss_output_genes()`, `ss_info()`, `ss_download()` (SHA-256 checked), `ss_models()` and `read_npz()`.
* Reads SuperSLIM model files of format `superslim-open-v1`; default model `open-v3` (seven systems); `open-v2` stays available.
* Predictions equal the Python package (maximum difference 4e-7 on the released model); CI regenerates the golden values from the Python package.
