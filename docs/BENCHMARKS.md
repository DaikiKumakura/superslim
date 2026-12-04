# Benchmarks

Everything here concerns the released model `superslim_open_v5.npz` (7,509,897 bytes; documentation in [`models/`](https://github.com/DaikiKumakura/superslim/tree/main/models)). Two quantities are reported per held-out target: **MAE** over output genes, and **target-specific signal**, the correlation of the predicted and observed response after subtracting each gene's mean over targets (excluding the perturbed gene itself). Intervals are 95% bootstrap intervals over targets. Training used only development targets; held-out targets (about 20%) were split by a hash of the gene name, and settings were chosen by cross-validation inside the development targets. The released model is retrained on all targets, so these numbers describe the design on held-out genes, not the released fit.

## 1. Held-out accuracy of every system

Gates were set in advance: signal lower bound above 0.05, and error below both predicting zero and predicting the median response.

| System | Held-out targets | Signal (95% CI) | Error vs predicting zero | Error vs median response | open-v4 signal | open-v5 setting |
|---|---|---|---|---|---|---|
| `k562_gwps` | 1,778 | **0.190** (0.181-0.200) | -3.04% | -2.72% | 0.168 | new |
| `hct116` | 2,430 | **0.095** (0.088-0.103) | -1.04% | -0.87% | 0.086 | new |
| `hek293t` | 2,542 | 0.104 (0.091-0.117) | -1.13% | -0.97% | 0.104 | open-v4 |
| `cd4_rest` | 2,031 | 0.548 (0.539-0.557) | -17.47% | -16.84% | 0.548 | open-v4 |
| `cd4_stim8hr` | 2,038 | **0.556** (0.548-0.563) | -16.76% | -16.29% | 0.555 | new |
| `cd4_stim48hr` | 2,035 | 0.521 (0.513-0.530) | -14.81% | -14.44% | 0.521 | open-v4 |
| `kolf2_strong` | 287 | 0.201 (0.172-0.228) | -12.75% | -2.04% | 0.201 | open-v4 |
| `rpe1_essential` | 378 | **0.547** (0.517-0.576) | -23.25% | -15.63% | 0.481 | new |
| `jurkat_essential` | 396 | **0.419** (0.396-0.442) | -11.54% | -8.90% | 0.369 | new |
| `hepg2_essential` | 330 | **0.462** (0.433-0.490) | -15.91% | -12.73% | 0.420 | new |

Systems marked "open-v4" keep the open-v4 setting (their predictions differ from open-v4 by less than 1e-6), so
their numbers are those of open-v4. Section 1b explains how the new settings were chosen and tested.

The three `*_essential` systems cover essential genes only (about 2,400 targeted genes per screen), so their numbers are not comparable with the genome-wide systems. `kolf2_strong` covers strong-effect targets only (the source file keeps perturbations that differ significantly from non-targeting cells), so its numbers are not comparable with the genome-wide systems; it is a predicted system only and is not an input source for the others. A further candidate (hiPSC) did not pass (signal 0.049, lower bound 0.044) and is not predicted. The median response carries no target-specific signal (0.00), so the signal is what the model adds. **Read the CD4 numbers with care:** the three CD4 states come from the same experiment, so each state's prediction uses the same gene's measured response in the sibling states as input; the numbers apply to genes that are measured in a sibling state (see section 4). The genome-wide systems contain many genes with little effect, so their signals are small by nature.

## 1b. What changed in open-v5 and how it was tested

open-v5 adds two kinds of response-free gene knowledge to the catalog features, DepMap 24Q4 CRISPR gene effects
(CC BY 4.0; 32 principal components) and a signed regulatory and signalling network from OmniPath (only relations
from openly licensed source databases; 16 + 16 singular vectors), lets a system use the responses of every other
system as inputs, and allows a larger response basis (up to 48 components). For each system the setting was chosen
by 5-fold cross-validation on the development targets only, then tested once on the held-out targets against the
open-v4 setting recomputed on the same split. The rule was fixed before any result: adopt the new setting only if
the 99.5% bootstrap interval of the paired difference in signal (95% with a Bonferroni correction over ten systems)
lies above 0 and the error does not worsen by 1% or more.

| System | Chosen setting | Signal difference (99.5% CI) | Error change (99.5% CI) | Decision |
|---|---|---|---|---|
| `k562_gwps` | DepMap + network, all sources, source dropout, K = 48 | +0.023 (+0.016 to +0.030) | -0.33% (-0.62 to -0.05) | adopted |
| `hct116` | DepMap + network, all sources, K = 48 | +0.010 (+0.004 to +0.016) | -0.01% (-0.17 to +0.16) | adopted |
| `hek293t` | all sources, K = 32 | +0.004 (-0.007 to +0.014) | +0.10% (-0.02 to +0.22) | kept open-v4 |
| `cd4_rest` | K = 32 | -0.001 (-0.003 to +0.001) | +0.06% (-0.05 to +0.17) | kept open-v4 |
| `cd4_stim8hr` | K = 32 | +0.001 (+0.0001 to +0.002) | +0.04% (-0.02 to +0.09) | adopted (very small gain) |
| `cd4_stim48hr` | K = 32 | +0.002 (-0.0001 to +0.003) | -0.08% (-0.18 to +0.02) | kept open-v4 |
| `kolf2_strong` | DepMap + network, all sources, K = 16 | +0.005 (-0.014 to +0.025) | +0.05% (-0.35 to +0.45) | kept open-v4 |
| `rpe1_essential` | DepMap + network, all sources, K = 48 | +0.067 (+0.040 to +0.093) | -2.72% (-4.23 to -1.28) | adopted |
| `jurkat_essential` | DepMap + network, all sources, K = 48 | +0.050 (+0.034 to +0.067) | -0.91% (-1.59 to -0.32) | adopted |
| `hepg2_essential` | DepMap + network, all sources, K = 48 | +0.042 (+0.021 to +0.064) | -0.59% (-1.47 to +0.39) | adopted |

The new gene knowledge helped the cancer cell lines and the essential-gene screens; it did not help primary CD4 T
cells, HEK293T or the iPSC line. With every other system's response hidden (a gene measured nowhere else), the
held-out signal of K562 rose from 0.086 to 0.128, of RPE1 from 0.281 to 0.337 and of HepG2 from 0.242 to 0.279.
The values of the new settings were measured after choosing them, so their intervals are descriptive. The code,
the fixed gene split and the list of inputs are in [`training/`](https://github.com/DaikiKumakura/superslim/tree/main/training).

Sections 2 to 5 were measured on the open-v4 design and are kept for reference.

## 2. Comparison with a SLIM-style baseline

A STRING-embedding bilinear model (our re-implementation of SLIM's recipe) trained on the same development targets and evaluated on the same held-out targets.

| System | Held-out targets | MAE: SLIM-style / SuperSLIM | Signal: SLIM-style / SuperSLIM |
|---|---|---|---|
| `k562_gwps` | 1,778 | 0.02661 / 0.02587 | 0.065 / 0.168 |
| `hct116` | 2,430 | 0.01674 / 0.01656 | 0.024 / 0.086 |
| `cd4_rest` | 2,031 | 0.03108 / 0.02566 | 0.024 / 0.548 |

## 3. Ablation (signal, 95% CI)

| Input / head | `k562_gwps` | `hct116` | `cd4_rest` |
|---|---|---|---|
| Catalog features only (linear + MLP) | 0.138 (0.129-0.147) | 0.035 (0.027-0.044) | 0.026 (0.008-0.043) |
| + responses of the same gene in the other systems (linear only) | 0.144 (0.135-0.153) | 0.078 (0.071-0.085) | 0.539 (0.530-0.548) |
| + small MLP mixed in (released design) | 0.168 (0.158-0.177) | 0.086 (0.078-0.094) | 0.548 (0.539-0.557) |

The other systems' responses carry most of the signal for HCT116 and the CD4 states; for K562 the catalog features already give most of it, and the MLP adds the most there (+0.02).

## 4. Dependence on how many other systems measured the gene (signal, then error as a share of predicting zero)

| Other systems with the gene | `k562_gwps` | `hct116` | `cd4_rest` |
|---|---|---|---|
| 0 | 0.090, 0.96 (n=19, few) | -0.302, 1.04 (n=1, few) | none |
| 1 | 0.316, 0.90 (n=54) | 0.074, 0.99 (n=423) | none |
| 2 or more | 0.164, 0.98 (n=1,705) | 0.088, 0.99 (n=2,006) | 0.548, 0.83 (n=2,031) |

Almost every held-out gene was measured in several other systems, so this cannot say how the model does for a gene measured nowhere else.

## 5. Learning curve (signal)

| Training targets (share of development set) | `k562_gwps` | `hct116` | `cd4_rest` |
|---|---|---|---|
| 25% | 0.139 (n=1,849) | 0.076 (n=2,522) | 0.520 (n=2,113) |
| 50% | 0.157 (n=3,698) | 0.078 (n=5,044) | 0.539 (n=4,226) |
| 100% | 0.168 (n=7,396) | 0.086 (n=10,089) | 0.548 (n=8,453) |

The curve is still rising at 100% for the genome-wide systems.

## 6. Runtime

### Python

Windows 11, 12 logical CPUs, Python 3.12, NumPy 2.2, SuperSLIM 1.0.0, measured on 2026-12-04. Decoded system
parameters are cached on first use, so a call after the first one for a system is faster than in 0.8.

| Quantity | Value |
|---|---|
| Model file | 7,509,897 bytes |
| Load (median of 5) | 597 ms |
| Peak memory, all systems used | 157 MB |
| Repeat calls and fresh load | bit-identical output, all values finite |

| System | Output genes | One gene (ms, median) | Genes per second (batch of 1,000) |
|---|---|---|---|
| `k562_gwps` | 8,248 | 0.18 | 12,511 |
| `hct116` | 14,685 | 0.37 | 8,007 |
| `hek293t` | 14,685 | 0.17 | 8,261 |
| `cd4_rest` | 6,089 | 0.13 | 15,913 |
| `cd4_stim8hr` | 6,089 | 0.16 | 15,173 |
| `cd4_stim48hr` | 6,089 | 0.14 | 15,859 |
| `kolf2_strong` | 15,419 | 0.17 | 7,425 |
| `hepg2_essential` | 9,624 | 0.37 | 10,906 |
| `jurkat_essential` | 8,882 | 0.19 | 11,859 |
| `rpe1_essential` | 8,749 | 0.19 | 11,866 |

Reproduce: `python benchmarks/bench_runtime.py --model model.npz`.

### R

The same PC, R 4.5.3, superslim (R) 1.0.0, measured on 2026-12-04. The base-R inference is slower than NumPy;
the values are the same (section 7).

| Quantity | Value |
|---|---|
| Load (median of 5) | 3.2 s |
| Repeat calls and fresh load | identical output, all values finite |

| System | Output genes | One gene (ms, mean of 200) | Genes per second (batch of 1,000) |
|---|---|---|---|
| `k562_gwps` | 8,248 | 3.7 | 1,639 |
| `hct116` | 14,685 | 5.9 | 877 |
| `hek293t` | 14,685 | 4.0 | 1,266 |
| `cd4_rest` | 6,089 | 2.9 | 2,703 |
| `cd4_stim8hr` | 6,089 | 2.8 | 2,326 |
| `cd4_stim48hr` | 6,089 | 2.5 | 2,564 |
| `kolf2_strong` | 15,419 | 3.7 | 1,266 |
| `hepg2_essential` | 9,624 | 3.8 | 1,351 |
| `jurkat_essential` | 8,882 | 3.7 | 1,389 |
| `rpe1_essential` | 8,749 | 4.2 | 1,515 |

Reproduce: `Rscript benchmarks/bench_runtime.R model.npz`. On Windows the timer resolution is about 10 ms, so the
one-gene time is a mean over consecutive calls rather than a median of single calls.

### Screening and signature ranking

Over all 21,688 input genes of `cd4_rest` (6,089 output genes), on the same PC: `screen` with the 5 strongest
decreases per gene took about 3 s in Python and 21 s in R; `reverse` with a 6,089-gene signature took about 7 s
in Python and 23 s in R. Memory grows with the chunk size (default 1,000 genes), not with the number of genes.

### How often `reverse` finds the true knockdown

Validation of the hit rates that `reverse` returns. For a knockdown held out from training, its measured response in
another cell type (the CD4 conditions count as one cell type, and so do the two iPSC lines) was the signature, and
the rank of the true knockdown among all 21,688 input genes was recorded with the package's own `reverse`
(`mode="mimic"`, default options). Models were retrained exactly as the released one (retraining on all targets
reproduced it exactly) but without the held-out knockdowns, and the source system of the signature was removed from
the model's inputs, so the model never saw the answer. The shipped table comes from 5-fold cross-validation over the
training knockdowns; the separate held-out knockdowns checked it. Rates are averaged over knockdowns (each counted
once); 95% intervals from 5,000 bootstrap resamples of knockdowns. "Same system" uses the knockdown's measured
response in the system itself (an upper bound).

| System | Knockdowns | Top 10 | Top 100 [95% interval] | Shipped table (top 100) | Same system (top 100) | Status |
|---|---|---|---|---|---|---|
| rpe1_essential | 378 | 5.2% | 15.9% [13.4, 18.5] | 15.5% | 37.0% | calibrated |
| hepg2_essential | 330 | 4.5% | 15.3% [12.8, 18.0] | 14.5% | 34.2% | calibrated |
| jurkat_essential | 396 | 3.8% | 10.5% [8.6, 12.5] | 11.5% | 29.6% | calibrated |
| k562_gwps | 1,767 | 1.5% | 5.9% [5.2, 6.6] | 6.3% | 15.8% | calibrated |
| kolf2_strong | 287 | 0.4% | 3.0% [1.7, 4.5] | 3.0% | 3.8% | calibrated |
| hct116 | 2,429 | 0.8% | 2.9% [2.5, 3.4] | 3.4% | 6.0% | experimental |
| hek293t | 2,523 | 0.3% | 2.0% [1.6, 2.3] | 2.5% | 3.4% | experimental |
| cd4_stim8hr | 2,012 | 0.1% | 1.0% [0.7, 1.2] | 1.1% | 44.0% | experimental, low |
| cd4_rest | 2,005 | 0.2% | 0.9% [0.7, 1.1] | 1.1% | 25.8% | calibrated, low |
| cd4_stim48hr | 2,009 | 0.1% | 0.9% [0.7, 1.1] | 1.0% | 49.6% | calibrated, low |

Chance is 0.05% for the top 10 and 0.46% for the top 100. All ten systems are above chance (lower end of a 99.5%
interval, adjusted for ten systems). "Experimental": the shipped table overestimated the held-out rate at the top 10
or the top 100. "Low": below three times chance within the top 100 (a threshold set after these results were seen);
a CD4 knockdown is recovered from a CD4 signature of another condition about 10% of the time, but barely from a
signature of another cell type. Restricting the signature to its 200 largest changes gave similar rates. Signatures
from disease or drug studies are further from a knockdown than these, so the rates are likely optimistic for them;
for a knockdown that was a training target the released model may rank it higher.

## 7. Correctness

- The package output equals an independent NumPy re-implementation written from the raw arrays (maximum absolute difference 0) for all ten systems, and is bit-identical across repeated calls and fresh loads (`verification.json` in the model repository).
- Thirteen synthetic-model tests (including the hit rates and warnings of `reverse`), including fixed expected values, `screen`, `reverse` and the command line, run in CI on Linux, Windows and macOS for Python 3.9-3.13, and with the oldest supported NumPy (1.22).
- The R package is checked in CI (`R CMD check` on Linux, Windows and macOS) against golden values regenerated from the Python code of the same commit, on a synthetic model and on the released model for fixed genes, `screen` and `reverse`; the maximum absolute
  difference is below 1e-6 (1e-5 for `reverse` scores).

## 8. Limits

- Only the systems in the model file are predicted; there is no transfer to unseen cell lines.
- Predictions for genes that were training targets are fitted values, not accuracy estimates.
- `reverse` scores are high for many knockdowns at once, because predicted responses resemble each other; read the ranking as hypotheses, together with the hit rates above.
- Predictions for genes a system never measured are extrapolations and were not validated against an independent measurement platform; treat them as hypotheses.
