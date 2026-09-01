# Output Structure

## Purpose

This document describes pipeline outputs that are already being generated in a stable enough form to share in repository documentation.

The current scope is intentionally limited to the `demo_project` example under `results/` and focuses on outputs that are already confirmed to exist:

- DEG tables
- DEG summary figures
- first pseudobulk DEG figure

Additional modules should be documented incrementally as their outputs stabilize.

## Example project layout

Current example output root:

- `results/demo_project/`

Top-level subdirectories currently created by the pipeline include:

- `figures/`
- `intermediate/`
- `logs/`
- `metadata/`
- `report/`
- `scenic/`
- `tables/`

Not every directory is fully populated yet. This document describes only the outputs that are currently worth treating as user-facing.

## Current user-facing outputs

### DEG tables

Directory:

- `results/demo_project/tables/deg/`

Files:

- `deg_full.tsv`
  - full cell-type-resolved `FindMarkers` result table across eligible cell types
  - intended for downstream filtering, QC, and custom analysis
- `deg_filtered.tsv`
  - filtered DEG result table using the pipeline's current reporting thresholds
  - intended as the more presentation-ready summary table

### DEG figures from `FindMarkers`

Directory:

- `results/demo_project/figures/deg_findMarkers/`

Files:

- `deg_count_barplot.png`
  - summary barplot of DEG counts across analyzed cell types
- `findmarkers_volcano_Fibroblast.png`
  - volcano plot for the `Fibroblast` cell type in the current demo run
- `findmarkers_heatmap_Fibroblast.png`
  - heatmap-style summary for the `Fibroblast` cell type in the current demo run

The cell-type suffix is expected to vary by run. Future runs may generate the same figure pattern for additional eligible cell types.

### Pseudobulk DEG figure

Directory:

- `results/demo_project/figures/deg_pseudobulk/`

Files:

- `pseudobulk_volcano_Fibroblast.png`
  - pseudobulk volcano plot for the `Fibroblast` cell type in the current demo run

As with the cell-level DEG figures, the cell-type suffix is expected to vary by run depending on eligibility and available biological replicates.

### Enrichment tables (g:Profiler / FGSEA)

`deg_gprofiler_combined.tsv`, `deg_fgsea_combined.tsv`, and the equivalent SCENIC/LIANA enrichment tables (`scenic_gprofiler.tsv`, `liana_gprofiler.tsv`) all share a common `p_value` / `adjusted_p_value` column pair, but the two columns don't mean the same thing in every table:

- **g:Profiler (ORA) tables**: `p_value` and `adjusted_p_value` are identical. `gprofiler2::gost()` is run with `correction_method = "fdr"` and only returns one already-corrected p-value field, so there is no separate raw value to report — this is expected, not a data extraction error, and matches g:Profiler's own web results.
- **FGSEA tables**: `p_value` (raw) and `adjusted_p_value` (Benjamini–Hochberg-corrected) genuinely differ, since the `fgsea` package computes and returns both separately.

## Supporting metadata currently generated

These files are useful for interpretation and reproducibility even though they are not the main result tables or figures.

### Metadata

Directory:

- `results/demo_project/metadata/`

Common files currently present:

- `project_summary.tsv`
  - compact project-level summary for the run
- `celltype_eligibility.tsv`
  - cell-type eligibility status used to determine which modules can run
- `deg_run_summary.tsv`
  - summary of DEG execution status
- `deg_skipped_celltypes.tsv`
  - cell types skipped for DEG and the recorded reasons
- `pseudobulk_run_summary.tsv`
  - summary of pseudobulk execution status
- `pseudobulk_skipped_celltypes.tsv`
  - cell types skipped for pseudobulk and the recorded reasons
- `config.resolved.yaml`
  - resolved configuration used for the run
- `input_summary.txt`
  - compact input summary captured at runtime

### Logs

Directory:

- `results/demo_project/logs/`

Common files currently present:

- `run_info.txt`
  - runtime start/end and execution context summary
- `sessionInfo.txt`
  - R session information for reproducibility

## Documentation policy

This repository does not aim to describe every generated file individually while the pipeline is still changing quickly.

Current policy:

- document stable result categories first
- document user-facing tables and figures before auxiliary files
- describe repeated file patterns by naming rule instead of listing every per-cell-type file
- add new sections when a module becomes stable enough that users would reasonably look for its outputs
