# SuperSLIM open v5 — model card

**Task.** Given a gene, predict the mean change in expression (log1p counts per 10,000; log1p CPM for `kolf2_strong`; log fold change for the hiPSC source) of every output gene after knocking it down, in one of ten learned systems. **Only these systems are predicted; there is no transfer to unseen cell lines or states.**

**File.** `superslim_open_v5.npz`, 7,509,897 bytes, format `superslim-open-v1` (unchanged), read by SuperSLIM 0.8.0 or newer (1.0.0 adds `screen` and `reverse`; 1.1.0 adds validated hit rates to `reverse`, see docs/BENCHMARKS.md of the package). NumPy only at inference.

## Training data (all terms verified; details in `provenance.json`)

| System | Data | Targets used | Output genes |
|---|---|---|---|
| `k562_gwps` | Replogle et al. 2022 genome-wide K562 CRISPRi (CC BY 4.0), rebuilt directly from the genome-wide screen | 9,174 | 8,248 |
| `hct116` | X-Atlas/Orion HCT116 (CC BY-NC-SA 4.0) | 12,519 | 14,685 |
| `hek293t` | X-Atlas/Orion HEK293T (CC BY-NC-SA 4.0) | 13,128 | 14,685 |
| `cd4_rest`, `cd4_stim8hr`, `cd4_stim48hr` | Primary human CD4+ T-cell Perturb-seq pseudo-bulk (MIT, use terms) | 10,484 / 10,549 / 10,523 | 6,089 |
| `kolf2_strong` | KOLF2.1J iPSC genome-scale CRISPRi atlas, "strong perturbations" file (CC BY 4.0) | 1,525 | 15,419 |
| `rpe1_essential` | Replogle et al. 2022 RPE1 CRISPRi, essential-gene screen (CC BY 4.0) | 2,012 | 8,749 |
| `jurkat_essential` | Nadig et al. Jurkat CRISPRi, essential-gene screen (CC BY 4.0 as redistributed by scPerturb) | 2,134 | 8,882 |
| `hepg2_essential` | Nadig et al. HepG2 CRISPRi, essential-gene screen (CC BY 4.0 as redistributed by scPerturb) | 1,817 | 9,624 |

An additional candidate, hiPSC (MIT), failed the pre-set accuracy gate as a predicted system (signal 0.049, lower bound 0.044 < 0.05). Its responses are used as an input feature source. Gene features: STRING embeddings, ESM-2, Reactome, Gene Ontology, and (new in open-v5) DepMap 24Q4 CRISPR gene effects (CC BY 4.0; 32 principal components, 14,252 of the 21,688 catalog genes) and a signed regulatory and signalling network from OmniPath (only relations from source databases under open licences, listed in `ATTRIBUTION.md`; 45,096 relations covering 6,565 genes; 16 + 16 singular vectors); no response data.

## Design

Per system: a median base vector, an INT8 basis of K components, and a latent response predicted by a ridge-linear map mixed with a small INT8 MLP, from gene features and the same gene's responses in the other systems (32-dimensional codes from each source). Six systems use the open-v5 setting; the other four keep the open-v4 setting, and their predictions differ from open-v4 by less than 1e-6.

| System | Setting | Gene features | Response sources | K |
|---|---|---|---|---|
| `k562_gwps` | open-v5 | + DepMap, + network | all other systems (with source dropout in training) | 48 |
| `hct116` | open-v5 | + DepMap, + network | all other systems | 48 |
| `hek293t` | open-v4 | catalog | K562, HCT116, hiPSC, CD4 ×3 (minus itself) | 24 |
| `cd4_rest`, `cd4_stim48hr` | open-v4 | catalog | the same six-source set minus itself | 24 |
| `cd4_stim8hr` | open-v5 (only K changed) | catalog | the same six-source set minus itself | 32 |
| `kolf2_strong` | open-v4 | catalog | K562, HCT116, HEK293T, hiPSC, CD4 ×3 | 24 |
| `rpe1_essential`, `jurkat_essential`, `hepg2_essential` | open-v5 | + DepMap, + network | all other systems | 48 | Output is floored so that expression cannot go below zero where a baseline exists (not for hiPSC); the perturbed gene itself is set to a constant (the median own-gene change in training).

## Validation (held-out genes, one evaluation per system)

Targets were split by a hash of the gene name (about 20% held out; the split is published as `training/splits/genes.tsv`); settings were chosen by 5-fold cross-validation inside the development targets only. Intervals are 95% bootstrap intervals over held-out targets. A system took the open-v5 setting only if, on the held-out targets, the 99.5% interval of the paired signal difference from the open-v4 setting (Bonferroni over ten systems) was above 0 and the error did not worsen by 1% or more (rule fixed before the evaluation; details in `docs/BENCHMARKS.md`). Values of the open-v5 settings were measured after choosing them, so their intervals are descriptive. The released model is retrained on all targets, so these numbers describe the design on held-out genes, not the released fit.

| System | Held-out targets | Target-specific signal | Error vs predicting zero | Error vs median response | Gate |
|---|---|---|---|---|---|
| `k562_gwps` | 1,778 | **0.190** (0.181-0.200); open-v4 0.168 | -3.04% (2.65 to 3.43) | -2.72% (2.35 to 3.09) | passed |
| `hct116` | 2,430 | **0.095** (0.088-0.103); open-v4 0.086 | -1.04% (0.87 to 1.23) | -0.87% (0.70 to 1.05) | passed |
| `hek293t` | 2,542 | 0.104 (0.091-0.117) | -1.13% (0.93 to 1.34) | -0.97% (0.78 to 1.17) | passed |
| `cd4_rest` | 2,031 | 0.548 (0.539-0.557) | -17.47% (16.81 to 18.13) | -16.84% (16.18 to 17.51) | passed |
| `cd4_stim8hr` | 2,038 | **0.556** (0.548-0.563); open-v4 0.555 | -16.76% (16.27 to 17.26) | -16.29% (15.78 to 16.82) | passed |
| `cd4_stim48hr` | 2,035 | 0.521 (0.513-0.530) | -14.81% (14.23 to 15.38) | -14.44% (13.87 to 15.02) | passed |
| `kolf2_strong` | 287 | 0.201 (0.172-0.228) | -12.75% (11.70 to 13.85) | -2.04% (1.47 to 2.61) | passed |
| `rpe1_essential` | 378 | **0.547** (0.517-0.576); open-v4 0.481 | -23.25% (21.18 to 25.20) | -15.63% (13.80 to 17.37) | passed |
| `jurkat_essential` | 396 | **0.419** (0.396-0.442); open-v4 0.369 | -11.54% (10.19 to 12.91) | -8.90% (7.75 to 10.03) | passed |
| `hepg2_essential` | 330 | **0.462** (0.433-0.490); open-v4 0.420 | -15.91% (13.51 to 18.21) | -12.73% (10.73 to 14.69) | passed |
| `hipsc` | 1,221 | 0.049 (0.044-0.055) | -0.41% | -0.18% | not passed |

"Target-specific signal" is the correlation between the predicted and observed response after subtracting each gene's mean over targets, excluding the perturbed gene. "Error" is the mean absolute error over output genes (a reduction is better). The genome-wide systems include many genes with little effect, so their numbers are small by nature; in the CD4+ T-cell data the responses are larger relative to the noise, so the same design reaches a much higher signal.

**`kolf2_strong` covers strong-effect targets only.** The source file keeps only perturbations whose cells differ significantly from non-targeting cells, so the system predicts responses of genes that, when knocked down in iPSCs, have a clear effect; its numbers are not comparable with the genome-wide systems, and its predictions for genes with weak effects are not meaningful. Its responses are an input source for the systems that use the open-v5 setting.

**The three `*_essential` systems cover essential genes only** (about 2,400 targeted genes per screen), so they predict responses of essential genes; their numbers are not comparable with the genome-wide systems. Like `kolf2_strong`, their responses are input sources for the systems that use the open-v5 setting. Unit: log1p counts per 10,000.

**Read the CD4 numbers with care.** The three CD4 states come from the same experiment, so each state's prediction uses the same gene's measured response in the sibling states as input; the high signal applies to genes measured in a sibling state. Without the other systems' responses, the catalog features alone give a signal of about 0.03 for `cd4_rest`.

## Verification

The package output equals an independent NumPy re-implementation from the raw arrays (maximum absolute difference 0) and is bit-identical across repeated calls and fresh loads (`verification.json`). The four systems kept at the open-v4 setting differ from open-v4 by at most 9.5e-7. The R package returns the same values as the Python package (maximum difference below 1e-6). The public training code in `training/` reproduces the evaluation exactly (checked for HepG2: every reported value identical).

## Limits

- Ten systems only. Unseen cell lines and states are not predicted.
- Predictions for genes that were training targets are fitted values, not accuracy estimates.
- For genes absent from a system's training data the model extrapolates from gene features and from the other systems. These predictions were not validated against an independent measurement platform; use them as hypotheses, not for decisions about drug targets.
- Responses of the HCT116 and HEK293T screens are small for most genes; use the signal values above to judge usefulness.
- The DepMap and network features improved the cancer cell lines and the essential-gene screens but not the CD4+ T cells, HEK293T or the iPSC line; why is not established.
- Non-commercial use only (CC BY-NC-SA 4.0). Primary CD4+ T-cell data: do not use for discriminatory or biased analyses (the data provider's terms).
