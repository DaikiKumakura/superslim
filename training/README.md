# Training and evaluation code of the open-v5 model

This folder holds the code that selected, evaluated and built `superslim_open_v5.npz`, the fixed gene split, and the
open-v4 reference values. Inference needs none of it: the `superslim` package (Python or R) only reads the model file.
The data are not included; the inputs are listed below with their sources, licences and SHA-256.

## What the code does

For each of the ten predicted systems:

1. **Stage 1** (dev genes only, 5-fold cross-validation, ridge only, basis rank K = 24): choose the gene features
   (F0 = open-v4 catalog features; F1 = + DepMap; F2 = + regulatory network; F3 = both), the response sources
   (S0 = the open-v4 sources; S1 = every other system) and source dropout (D0 = none; D1 = duplicated rows with source
   blocks dropped with probability 0.3).
2. **Stage 2** (same folds): choose K in {16, 24, 32, 48}, the ridge strength, the response scale s and the MLP
   mixing weight alpha.
3. **Final evaluation**, once, on the held-out genes: the chosen setting against the open-v4 setting recomputed on
   the same split. The new setting is adopted only if the 99.5% bootstrap interval (Bonferroni over ten systems;
   5,000 target resamples, seed 117) of the difference in target-specific signal is above 0, the MAE does not worsen
   by 1% or more, and the open-v4 quality gates still pass. Otherwise the system keeps the open-v4 setting.
4. **Build**: every system is retrained on all its targets with its final setting and written in the unchanged
   `superslim-open-v1` format.

The metric, target-specific signal, is the Pearson correlation per target between predicted and observed changes
after removing the mean over targets, leaving out the target's own gene (`src/common.py`, `row_signal`).

## Files

| Path | Content |
|---|---|
| `splits/genes.tsv` | The fixed split: one row per catalog gene with `set` (`dev` or `final`) and `fold` (0-4, used for dev genes). The same split serves every system. |
| `reference/open_v4.json` | open-v4 setting, dev MAE and final signal per system (the reference of the adoption test). |
| `src/features.py` | The new response-free gene features (DepMap PCA 32 + flag; regulatory network SVD 16 out + 16 in + flag). |
| `src/evaluate.py` | Stages 1-3. Writes `runs/open-v5/results/stage1_<system>.json`, `stage2_<system>.json`, `eval_<system>.json`. Resumable. |
| `src/export.py` | Build and check of the model file. |
| `src/pipeline.py`, `common.py`, `crossfeat.py`, `head.py`, `mlp.py`, `stats_utils.py`, `export_utils.py` | Data loading, response codes, the low-rank head, the INT8 MLP, bootstrap and packing. |
| `data_prep/` | Conversions from the public single-cell files to per-target mean responses (see below). |

## Inputs

Put the files under `training/data/` (ignored by git) with these names.

| File (under `data/`) | Source | Licence | SHA-256 |
|---|---|---|---|
| `external/k562_gwps_means_log.npz` | K562 genome-wide Perturb-seq (Replogle 2022), scPerturb Zenodo 13350497 | CC BY 4.0 | `734a0d4b52d4b520eebe64433a570e0c1549c1ada80306a28da239361f5d2c14` |
| `external/orion/orion_HCT116_delta.npz` | X-Atlas/Orion HCT116 (Hugging Face), `data_prep/orion_pseudobulk.py` | CC BY-NC-SA 4.0 | `7c9ff9bd0dd9e4557183551bb564a621cbfe9ad87815fee89cc8d0ef188a47e2` |
| `external/orion/orion_HEK293T_delta.npz` | X-Atlas/Orion HEK293T, `data_prep/orion_pseudobulk.py` | CC BY-NC-SA 4.0 | `aaec78dbc6d39eaf0d8036c77fe3a4d5c52526f7e50029f8f5e119b442b44f0e` |
| `external/hipsci_crispri/hipsci_lfc.npz` | hiPSC CRISPRi screen, figshare 26819743, `data_prep/hipsci_matrix.py` | MIT | `0eb21dcfed9d297e452a3419548c6f0336187e520282f8d4e5b177e2c128b30f` |
| `external/cd4_marson/cd4_Rest_pseudobulk.npz` | Primary CD4+ T cells, CZ Virtual Cell Models | MIT with use terms | `c4932bca72d151d24aaee690e5bc155c7780a69749c2dbb66c8b06a4ac2e5adb` |
| `external/cd4_marson/cd4_Stim8hr_pseudobulk.npz` | same | MIT with use terms | `f07ad94ac193e9a79282ad39d7761fdd5d78b39326dd87d2abc40a075869648e` |
| `external/cd4_marson/cd4_Stim48hr_pseudobulk.npz` | same | MIT with use terms | `baab31e2fe66a2c781880bf913115b06a3818c011d161cb0dd4209cfca615aa1` |
| `external/kolf2_1j/kolf2_strong_means_log.npz` | KOLF2.1J strong perturbations, figshare+ 27261219, `data_prep/kolf_pseudobulk.py` | CC BY 4.0 | `5e756baa50893785d90f941156cf5a3fc5e3e4670784694a5d60e2854a193d3e` |
| `external/scperturb/rpe1_essential_means_log.npz` | RPE1 essential screen (Replogle 2022), scPerturb Zenodo 13350497, `data_prep/scperturb_pseudobulk.py` | CC BY 4.0 | `65a2dced81d0c98f57cb9acbe96efc3b04eac20ef86c611dda73a57ca7aa16d9` |
| `external/scperturb/jurkat_essential_means_log.npz` | Jurkat essential screen (Nadig 2024), scPerturb Zenodo 13350497 | CC BY 4.0 as redistributed by scPerturb | `9fd59fc1c1fe3c54069b9fc59daf1e92e31ec6842897a334c0b5b139c0d6b954` |
| `external/scperturb/hepg2_essential_means_log.npz` | HepG2 essential screen (Nadig 2024), scPerturb Zenodo 13350497 | CC BY 4.0 as redistributed by scPerturb | `c189aa31d8f32e58bc63b456e59ce8cd1a5ba726c07a79d90f53c08a566e2b6b` |
| `catalog_features.npz` | Catalog genes with STRING embeddings (as distributed with SLIM, MIT) and ESM-2 features (`names`, `combined129`) | STRING CC BY 4.0; ESM-2 MIT; see `models/ATTRIBUTION.md` | `0eb9ddc1fee9477463d30199fcfe3e09e91516340eadf6898d58e78169004aea` |
| `functional_features.npz` | Reactome and GO features of the same genes (`genes`, `R4`) | Reactome CC0; GO CC BY 4.0 | `89dce37d674f48243d0a14830b510de3dc1992d1facd7c911b5b49afc7677539` |
| `external/depmap/CRISPRGeneEffect.csv` | DepMap 24Q4 Public, figshare 27993248 | CC BY 4.0 | `3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b` |
| `external/omnipath/collectri.tsv`, `omnipath.tsv`, `resources.json` | OmniPath web service, retrieved 2026-12-01T11:21:59Z; only relations with at least one source database under CC BY, CC0, MIT, BSD or Apache are used | per source database | `d750b08a…`, `b1495202…`, `4064ee6e…` |

**Reproducibility limits.** The conversion scripts of the K562 and CD4 inputs, and of `catalog_features.npz` and
`functional_features.npz`, are not available. With the files above (checked by SHA-256) the selection, evaluation
and build are reproducible; from the raw public data they are not, for these inputs.

## Running

Requirements (versions used): Python 3.12, NumPy 2.2, scikit-learn 1.8, PyTorch 2.11 (CPU), threadpoolctl 3.5,
SciPy 1.14; `data_prep/` also needs pandas, pyarrow and h5py. About 6 GB of free memory is enough (one system is
loaded at a time).

```bash
cd training
python -u src/features.py                       # data/features_v5.npz and runs/open-v5/results/data_manifest.json
python -u src/evaluate.py eval                  # all systems (or name some: eval hepg2_essential k562_gwps)
python -u src/export.py build                   # runs/open-v5/superslim_open_v5.npz
python -u src/export.py check superslim_open_v4.npz
```

Random seeds are fixed (feature PCA/SVD 37, response codes 38, folds from `splits/genes.tsv`, source dropout
117 + fold, MLP seeds 0 and 1, bootstrap 117). The
results of the published model are in `docs/BENCHMARKS.md` and the model card in `models/`.
