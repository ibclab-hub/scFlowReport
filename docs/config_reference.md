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
- `report`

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
- notes: current MVP is human-focused and validation requires `human`

### `project.seed`

- required: no
- type: integer
- default: `1234`
- current use: stored in resolved config; not every module depends on it directly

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
- notes: current MVP requires `RNA`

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
- current use: reserved metadata field; not required for current MVP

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

### `deg.method`

- required: no
- type: string
- default behavior: `findmarkers`
- current implemented value: `findmarkers`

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

### `pseudobulk.method`

- required: no
- type: string
- current implemented value: `edgeR`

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

## `liana`

### `liana.mode`

- required: no
- type: string
- current expected value: `run_per_group`

### `liana.min_cells`

- required: no
- type: integer
- default: `10`
- current use: minimum cells per identity for LIANA

### `liana.generate_circos`

- required: no
- type: boolean
- default behavior: `true` in example/reference configs

### historical `liana.method` and `liana.resource`

- required: no
- current status: not required
- current status in code: not used by the active LIANA wrapper path
- recommendation: omit them from new configs unless future wrapper behavior explicitly brings them back

## `scenic`

### `scenic.mode`

- required: no
- type: string
- current expected value: `export_then_external_run`

### `scenic.run_per_celltype`

- required: no
- type: boolean
- current expected value: `true`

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

### `report.title`

- required: no
- type: string
- current use: report page title

### `report.embed_summary_data`

- required: no
- type: boolean
- current use: report builder behavior

### `report.link_full_tables`

- required: no
- type: boolean
- current use: report builder behavior

## Recommended starting point

For most users:

- start from [config.example.yaml](../config.example.yaml)
- use `analysis.run_scenic` for `run_full_pipeline.sh`
- keep relative paths near the config file when possible
