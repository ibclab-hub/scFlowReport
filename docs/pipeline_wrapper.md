# Pipeline Wrapper

## Purpose

This document describes how the current executable wrappers are split, what each one is responsible for, and how path handling works in the staged full-pipeline flow.

## Wrapper layers

### `run_full_pipeline.sh`

Top-level staged wrapper.

Responsibilities:

1. render derived pass configs
2. create the host output directory scaffold early
3. optionally preprocess a Seurat v5-style object into a compatible intermediate RDS
4. run R analysis pass 1
5. run pySCENIC batch execution
6. run R analysis pass 2
7. create `report_bundle.zip`

This is the preferred entrypoint for end-to-end execution.

### `run_prepare_seurat_container.sh`

Compatibility-preprocessing wrapper.

Responsibilities:

- run preprocessing in the Seurat-v5-capable image
- join layers when needed
- coerce `Assay5` to `Assay` when needed
- write a compatible intermediate object for downstream passes

### `run_pipeline_container.sh`

Containerized R-pass wrapper.

Responsibilities:

- mount repository code
- mount the selected config directory
- optionally mount explicit input and output directories
- execute `run_pipeline.R` inside the r-analysis image

### `run_pyscenic_container.sh`

Containerized pySCENIC batch wrapper.

Responsibilities:

- resolve whether the provided path is the project output root or the `scenic/` root
- mount the scenic working directory into the pySCENIC image
- call the in-container batch runner

### `run_pipeline.sh`

Direct single-pass R wrapper.

This is useful when:

- debugging one analysis pass
- iterating on DEG or plotting behavior
- bypassing the staged full wrapper temporarily

## Execution model

### Full staged flow

```text
config.yaml
  -> run_full_pipeline.sh
    -> render_full_pipeline_configs.R
    -> run_prepare_seurat_container.sh   (optional)
    -> run_pipeline_container.sh         (pass1)
    -> run_pyscenic_container.sh
    -> run_pipeline_container.sh         (pass2)
    -> report_bundle.zip
```

### R pass contents

`run_pipeline.R` performs:

1. config loading
2. Seurat validation
3. result scaffold initialization
4. overview outputs
5. DEG
6. pseudobulk
7. DEG enrichment
8. DEG and enrichment plotting
9. SCENIC export or import, depending on config
10. LIANA execution and postprocessing
11. LIANA plotting
12. static report generation

## Path policy

Current repository policy:

- relative paths are resolved from the config file directory
- absolute paths are used as-is

This applies to:

- `input.seurat_object`
- `project.output_dir`

Inside the staged full wrapper, derived pass configs are rewritten to stable container paths so that:

- host paths remain user-facing and reproducible
- container paths remain internally consistent across prepare, pass1, pass2, and report steps

## SCENIC behavior

Current SCENIC execution model:

- R pass 1 exports per-cell-type input matrices
- external pySCENIC batch execution runs afterwards
- R pass 2 imports pySCENIC outputs and generates SCENIC summaries, tables, figures, and report content

This is controlled in the full wrapper by:

- `analysis.run_scenic: true|false`

Internally, the full wrapper converts this into pass-specific behavior:

- pass 1: export on, import off
- pass 2: export off, import on

## Docker images

Current default images:

- `nayoungpark/r-analysis:v3`
- `nayoungpark/pyscenic-custom:v1`

These are only defaults. They can be overridden with environment variables:

- `SCFLOWREPORT_R_ANALYSIS_IMAGE`
- `SCFLOWREPORT_PREP_IMAGE`
- `SCFLOWREPORT_PYSCENIC_IMAGE`

## Output ownership note

The full wrapper now creates the host output directory scaffold before containerized analysis begins.

This is important because:

- example runs may skip the prepare step
- if Docker creates the top-level output directory first, ownership may differ from the host user
- early host-side directory creation reduces downstream permission problems for `report_bundle.zip`

## Recommended usage

### End-to-end run

```bash
bash run_full_pipeline.sh /path/to/config.yaml 4 0
```

### Direct single-pass run

```bash
bash run_pipeline.sh /path/to/config.yaml
```

### Direct pySCENIC batch run against an existing scenic directory

```bash
bash run_pyscenic_container.sh /path/to/output_dir/scenic 4 0
```
