# Input Contract

## Purpose

`scFlowReport` accepts a previously processed scRNA-seq Seurat object and runs comparative downstream analyses for one configured `group1 vs group2` comparison at a time.

The workflow is intentionally strict so the workflow stays reproducible and easier to validate.

## Scope assumptions

- input object must be a Seurat object saved as `.rds`
- the object must contain an `RNA` assay
- standard preprocessing has already been completed upstream
- clustering has already been completed upstream
- cell-type annotation has already been completed upstream
- the workflow runs one comparison at a time
- the current implementation supports human data

## Path resolution

Path handling is intentionally simple:

- relative paths are resolved from the config file directory
- absolute paths are used as-is

This applies to:

- `input.seurat_object`
- `project.output_dir`

## Built-in example mode

For quick smoke tests, `input.seurat_object` may also be set to one of these keywords:

- `example_pbmc_small`
- `pbmc_small`
- `example:pbmc_small`
- `example_ifnb`
- `ifnb`
- `example:ifnb`

In that mode, the pipeline loads `Seurat::pbmc_small` directly instead of reading an external `.rds` file.

For `pbmc_small`, the loader also creates helper metadata columns so the example can be used with the normal config contract:

- `scfr_celltype`
- `scfr_group`
- `scfr_sample`

Recommended example config values:

- `celltype_col: scfr_celltype`
- `group_col: scfr_group`
- `sample_col: scfr_sample`

Recommended use:

- treat `pbmc_small` as a tiny smoke-test dataset
- use it for the fastest checks of config parsing, DEG, plotting, and report generation
- do not treat it as the main example for broad pipeline coverage

For `ifnb`, the processed dataset can be used directly with:

- `celltype_col: seurat_annotations`
- `group_col: stim`
- `sample_col: orig.ident`

Recommended use:

- treat `ifnb` as the preferred built-in example for broader pipeline testing
- use it for DEG, enrichment, LIANA, SCENIC export, and report wiring checks

Note:

- this is mainly a pipeline smoke-test path
- `pbmc_small` is intentionally tiny, so pseudobulk and other sample-hungry modules may skip
- `ifnb` gives broader coverage, but pseudobulk is still expected to skip because it has only one sample identity per group
- because `ifnb` has only one sample per group, its `findmarkers_heatmap_<celltype>_sample.png` (per-sample z-score) and `findmarkers_heatmap_<celltype>.png` (group-average-of-per-sample z-score) figures are still generated (unlike pseudobulk), but every gene's z-score collapses to the same magnitude (exactly ±1/√2, or 0 if the two sample means are equal) — a mathematical property of standardizing across only 2 values, not a reflection of actual effect size. On this example, read these two heatmaps for direction (up/down) only, not for relative magnitude across genes; the magnitude comparison becomes meaningful once a comparison has more than one sample per group.

## Required object properties

The Seurat object must provide:

- an `RNA` assay
- cell metadata with no missing values for required grouping columns
- enough cells per cell type for cell-level testing
- enough biological samples per group for pseudobulk testing

## Required user-supplied metadata fields

The user must specify the names of these metadata columns in the config:

- `celltype_col`: cell-type annotation column
- `sample_col`: biological sample identifier column
- `group_col`: comparison group column

## Optional user-supplied metadata fields

- `subject_col`: donor or patient identifier when different from sample
- `cluster_col`: clustering label column for reference and plotting
- `umap_reduction`: reduction name for UMAP plotting, default `umap`
- `celltypes`: optional list of cell types to analyze; `null` means use all values in `celltype_col`

## Required comparison definition

The user must provide one comparison at a time:

- `group1`
- `group2`

The values must exist in `group_col`.

## Recommended metadata semantics

### `celltype_col`

- represents final or near-final biological annotation
- should not be an unnamed temporary clustering column unless no better label exists
- should not contain empty strings for cells included in analysis

### `sample_col`

- should represent biological replicate identity
- must not be a per-cell barcode or per-lane technical label
- is a required config field for the whole pipeline
- if missing, the pipeline should fail during config validation rather than silently disabling pseudobulk
- if the number of unique samples per comparison group is too small, only pseudobulk should be skipped
  - other modules should continue as long as their own eligibility conditions are met

### `group_col`

- should encode the top-level comparison of interest
- the current implementation assumes exactly two user-selected groups per run
- support for multiple named comparisons is planned later

## Analysis behavior under this contract

### Differential expression

The workflow will attempt `group1 vs group2` within each eligible cell type.

Current DEG modes:

- cell-level DEG with `Seurat::FindMarkers`
- pseudobulk DEG with `edgeR`

Eligibility rules:

- cell-level DEG requires at least 20 cells in `group1` and at least 20 cells in `group2` within a given cell type
- pseudobulk requires at least 3 unique samples per group
- pseudobulk also requires at least 10 cells per `sample_col x celltype_col` unit contributing to the pseudobulk comparison

If a cell type fails eligibility for one module, that module should be skipped for that cell type with an explicit reason while other eligible cell types continue.

If the comparison has too few biological samples for pseudobulk at all, that should not stop the rest of the pipeline. It should only produce a clear pseudobulk skip signal.

### LIANA

The workflow will subset the object by `group1` and `group2` separately, run or import LIANA results per group, and then build comparative summaries across groups.

This should be described as condition-resolved communication profiling, not formal differential communication statistics.

Expected behavior:

- LIANA is run separately for `group1` and `group2`
- cell identities are defined by the configured `celltype_col`
- results are saved both in raw LIANA form and in a standardized table for downstream comparison

### pySCENIC

The workflow will prepare per-cell-type expression matrices from the Seurat object for selected cell types.

Cell-type selection behavior:

- the current implementation uses all values present in the configured `celltype_col`
- if `metadata.celltypes` is provided, only those selected cell types are analyzed
- downstream module-specific eligibility filters still apply per cell type

Expected behavior:

- pySCENIC runs externally in a separate conda environment
- input is exported from the Seurat object
- output is imported back into the reporting workflow
- exported matrices are generated per selected cell type
- genes are filtered by minimum nonzero-cell fraction before export
- project-local `scenic/input` and `scenic/output` directories are created automatically under `project.output_dir`


## Public example data note

Private or unpublished datasets may be used for internal development checks, but public demo examples and repository documentation should use published or openly distributable data.
