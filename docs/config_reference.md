# Config Reference

This document describes the current `scFlowReport` configuration contract.

## Path policy

- relative paths are resolved from the config file directory
- absolute paths are used as-is

This applies to:

- `input.seurat_object`
- `project.output_dir`
- `scenic.db_dir`

## Top-level sections

Required top-level sections:

- `project`
- `input`
- `metadata`
- `comparison`

Common optional top-level sections:

- `analysis`
- `deg`
- `pseudobulk`
- `eligibility`
- `enrichment`
- `liana`
- `scenic`

(A `report:` section is not currently read by the pipeline — see the `report` section below.)

## `project`

### `project.name`

- required: yes
- type: string
- current use: project label used in summaries and logs

### `project.output_dir`

- required: yes
- type: path
- relative allowed: yes
- current use: root directory for all run outputs

### `project.species`

- required: yes
- type: string
- current allowed value: `human`
- notes: current implementation is human-focused and validation requires `human`

### `project.seed`

- required: no
- type: integer
- default: `1234`
- current use: stored in `metadata/config.resolved.yaml` for run provenance only
- notes: not currently wired into any RNG in the R pipeline. The pySCENIC/AUCell step uses its own fixed internal seed regardless of this value. Treat this field as a placeholder for future reproducibility work rather than an active control.

## `input`

### `input.seurat_object`

- required: yes
- type: path or built-in example keyword
- relative allowed: yes
- built-in examples:
  - `example_pbmc_small`
  - `pbmc_small`
  - `example:pbmc_small`
  - `example_ifnb`
  - `ifnb`
  - `example:ifnb`

### `input.assay`

- required: yes
- type: string
- current allowed value: `RNA`

### `input.umap_reduction`

- required: no
- type: string
- default: `umap`
- notes:
  - if missing in the object, overview UMAP plots may skip
  - validation warns rather than hard-failing

## `metadata`

### `metadata.celltype_col`

- required: yes
- type: string
- current use: defines analysis cell types and per-cell-type splitting

### `metadata.celltypes`

- required: no
- type: `null` or list of strings
- default: `null`
- meaning:
  - `null`: use all values in `celltype_col`
  - list: restrict analysis to the selected cell types

### `metadata.sample_col`

- required: yes
- type: string
- current use: sample identity for pseudobulk eligibility and summaries
- notes: pipeline fails if the column is missing

### `metadata.group_col`

- required: yes
- type: string
- current use: defines `group1` vs `group2`

### `metadata.subject_col`

- required: no
- type: string or `null`
- default: `null`
- current use: reserved metadata field; not required for current implementation

### `metadata.cluster_col`

- required: no
- type: string or `null`
- default: `null`
- current use: reserved metadata field; useful for reference only

## `comparison`

### `comparison.name`

- required: yes
- type: string
- current use: comparison label in summaries and reports

### `comparison.group1`

- required: yes
- type: string or numeric-like value
- current requirement: must exist in `metadata.group_col`

### `comparison.group2`

- required: yes
- type: string or numeric-like value
- current requirement: must exist in `metadata.group_col`

## `analysis`

### `analysis.run_overview`

- required: no
- type: boolean
- default: `true`

### `analysis.run_deg`

- required: no
- type: boolean
- default: `true`

### `analysis.run_pseudobulk`

- required: no
- type: boolean
- default: `true`

### `analysis.run_deg_enrichment`

- required: no
- type: boolean
- default: `true`

### `analysis.run_liana`

- required: no
- type: boolean
- default: `true`

### `analysis.run_scenic`

- required: no
- type: boolean
- recommended for: `run_full_pipeline.sh`
- meaning:
  - `true`: full wrapper orchestrates SCENIC export -> pySCENIC batch -> SCENIC import
  - `false`: full wrapper skips SCENIC stages

### `analysis.run_scenic_export`

- required: no
- type: boolean
- default: `true`
- recommended for: direct `run_pipeline.R` / `run_pipeline.sh`

### `analysis.run_scenic_import`

- required: no
- type: boolean
- default: `false`
- recommended for: direct `run_pipeline.R` / `run_pipeline.sh`

### `analysis.run_report`

- required: no
- type: boolean
- default: `true`

## `deg`

Cell-level DEG always runs via `Seurat::FindMarkers`; there is currently only one implemented method, so no `deg.method` switch exists in the config.

### `deg.min_pct`

- required: no
- type: numeric
- typical range: `0` to `1`
- current use: passed into cell-level DEG behavior

### `deg.log2fc_threshold`

- required: no
- type: numeric
- typical range: `>= 0`
- current use: DEG filtering/reporting threshold

### `deg.adjusted_p_threshold`

- required: no
- type: numeric
- typical range: `0` to `1`
- current use: DEG filtering/reporting threshold

### `deg.heatmap_top_n`

- required: no
- type: integer
- current use: number of top genes used in DEG heatmaps when supported

## `pseudobulk`

Pseudobulk DEG always runs via the `edgeR` quasi-likelihood framework; there is currently only one implemented method, so no `pseudobulk.method` switch exists in the config.

### `pseudobulk.min_cells_per_sample_celltype`

- required: no
- type: integer
- default: `10`
- current rule: minimum cells per `sample x cell type` unit for pseudobulk eligibility

### `pseudobulk.min_samples_per_group`

- required: no
- type: integer
- default: `3`
- current rule: minimum samples per comparison group for pseudobulk eligibility

### `pseudobulk.adjusted_p_threshold`

- required: no
- type: numeric
- typical range: `0` to `1`

### `pseudobulk.log2fc_threshold`

- required: no
- type: numeric
- typical range: `>= 0`

## `eligibility`

### `eligibility.min_cells_per_group_celltype_deg`

- required: no
- type: integer
- default: `20`
- current rule: minimum cells in each group within a cell type for cell-level DEG eligibility

## `enrichment`

**Note on `p_value` vs. `adjusted_p_value` in enrichment output tables:** for g:Profiler (ORA) results — in `deg_gprofiler_combined.tsv`, `scenic_gprofiler.tsv`, and `liana_gprofiler.tsv` — these two columns always hold identical values. `gprofiler2::gost()` is called with `correction_method = "fdr"` and returns a single already-corrected `p_value` field; it does not expose a separate raw p-value, so both output columns are populated from that same corrected value. This matches what g:Profiler's own web interface shows and is expected, not a bug. For FGSEA results (`*_fgsea.tsv`), `p_value` and `adjusted_p_value` are genuinely different: the `fgsea` package returns raw (`pval`) and Benjamini–Hochberg-adjusted (`padj`) p-values as separate columns.

### `enrichment.run_gprofiler`

- required: no
- type: boolean
- default: `true`

### `enrichment.run_fgsea`

- required: no
- type: boolean
- default: `true`

### `enrichment.organism`

- required: no
- type: string
- default: `hsapiens`

### `enrichment.sources`

- required: no
- type: `null` or list of strings
- default: `null`
- meaning:
  - `null`: use all available `g:Profiler` sources
  - list: request only selected sources

### `enrichment.min_genes_for_ora`

- required: no
- type: integer
- default: `5`

### `enrichment.min_ranked_genes_for_fgsea`

- required: no
- type: integer
- default: `20`

### `enrichment.fgsea_collection`

- required: no
- type: string
- default: `H`
- example values: `H`, `C2`, `C5`

### `enrichment.fgsea_subcollection`

- required: no
- type: string or `null`
- default: `null`
- notes:
  - may be useful for some MSigDB collections
  - keep `null` unless a subcollection is explicitly needed

### `enrichment.fgsea_min_size`

- required: no
- type: integer
- default: `15`

### `enrichment.fgsea_max_size`

- required: no
- type: integer
- default: `500`

### `enrichment.fgsea_eps`

- required: no
- type: numeric
- default: `1e-10`

### `enrichment.plot_top_n`

- required: no
- type: integer
- default: `10`
- current use: number of top terms shown per direction in g:Profiler/FGSEA summary plots

### `enrichment.background_mode` (opt-in)

- required: no
- type: string
- default: `"genome"` (i.e. this key is intentionally **not** set in `defaults$enrichment`, so omitting it keeps the original whole-genome g:Profiler background)
- allowed values: `"genome"`, `"detected"`
- current use: when set to `"detected"`, restricts the g:Profiler over-representation background to genes actually detected in the corresponding cell type instead of the whole annotated genome (addresses the reviewer request re: Wijesooriya et al. 2022)
- notes: applies identically to cell-level (`FindMarkers`) and pseudobulk (`edgeR`) DEG enrichment. Both `deg_full.tsv` and `pseudobulk_full.tsv` carry `pct_group1`/`pct_group2` columns (fraction of cells with nonzero counts per group, computed on the same per-cell count matrix each module operates on), so `background_mode: detected` uses the same detected-gene definition in both cases.

### `enrichment.background_min_pct` (opt-in)

- required: no
- type: numeric
- default: `0.05` (only takes effect when `background_mode: detected` is set; otherwise unused)
- current use: minimum per-group detection fraction for a gene to be included in the detected-gene background

### `enrichment.fgsea_rank_metric` (opt-in)

- required: no
- type: string
- default: `"signed_log2fc"` (this key is intentionally not set in `defaults$enrichment`, so omitting it reproduces the original ranking behavior)
- allowed values: `"signed_log2fc"`, `"signed_neg_log10_padj"`, `"pi_value"` (`pi_value` is the config/code name for what the manuscript describes as the composite metric combining log2 fold change and −log10(adjusted P value))
- current use: gene-ranking metric used to build the FGSEA input vector

### `enrichment.custom_gmt_path` (opt-in)

- required: no
- type: path
- default: unset (NULL); when unset, FGSEA uses `fgsea_collection`/`fgsea_subcollection` from MSigDB as before
- current use: path to a user-supplied GMT file; when set, FGSEA runs against these custom pathways instead of MSigDB, and `fgsea_collection`/`fgsea_subcollection` are ignored

## `liana`

### `liana.min_cells`

- required: no
- type: integer
- default: `10`
- current use: minimum cells per identity for LIANA

### `liana.generate_circos`

- required: no
- type: boolean
- default behavior: `true` in example/reference configs

Historical `liana.mode`, `liana.method`, and `liana.resource` fields have been removed from `config.example.yaml`, `example/Ifnb/ifnb_config.yaml`, and the built-in config defaults, since none of them are read by the active LIANA wrapper path (LIANA always runs the single implemented per-group mode). If you have older config files carrying these keys, they can simply be deleted — they were always ignored.

## `scenic`

Scenic export/import currently only implements the single `export_then_external_run`, per-cell-type flow, so no `scenic.mode` or `scenic.run_per_celltype` switches exist in the config.

### `scenic.selected_celltypes`

- required: no
- type: list or empty list
- current use: export/import-side SCENIC cell type restriction

### `scenic.min_pct_cells_expressed`

- required: no
- type: numeric
- default: `0.01`
- current use: gene filtering before SCENIC export

### `scenic.diff_auc_threshold`

- required: no
- type: numeric
- default: `0.03`
- current use: SCENIC differential activity filtering

### `scenic.diff_adjusted_p_threshold`

- required: no
- type: numeric
- default: `0.05`

### `scenic.enrichment_top_n_targets_per_regulon`

- required: no
- type: integer
- default: `200`
- current use: controls the size of per-regulon enrichment target sets

### `scenic.enrichment_importance_quantile`

- required: no
- type: numeric
- default: `0.9`
- typical range: `0` to `1`

### `scenic.db_dir`

- required: no for the R passes themselves
- required: yes for external pySCENIC execution when the external helper needs a database path
- type: path

### `scenic.n_workers`

- required: no
- type: integer
- default: `4`

### `scenic.subsample_cells`

- required: no
- type: integer
- default: `0`
- meaning:
  - `0`: no subsampling
  - positive integer: reserved for workflows that support subsampling

## `report`

There is currently no `report` section read by the pipeline. `report.title`, `report.embed_summary_data`, and `report.link_full_tables` were removed from `config.example.yaml` and `example/Ifnb/ifnb_config.yaml`: the static report/report_bundle builder (`scripts/build_demo_report.py`) does not take a config file at all and never read these fields. If per-run report titling or table-linking options are added later, document them here at that time.

## Recommended starting point

For most users:

- start from [config.example.yaml](../config.example.yaml)
- use `analysis.run_scenic` for `run_full_pipeline.sh`
- keep relative paths near the config file when possible
