# scFlowReport

`scFlowReport` is a configuration-driven downstream scRNA-seq workflow that starts from a processed, cell-type-annotated Seurat object and produces comparative analysis outputs plus a static HTML report.

Current implemented scope includes:

- input and metadata validation
- overview summaries and eligibility tables
- cell-type-resolved `FindMarkers` DEG
- pseudobulk `edgeR` DEG when replicate requirements are met
- DEG enrichment with `g:Profiler` and `FGSEA`
- LIANA per-group execution, comparison, and enrichment
- SCENIC input export, external pySCENIC integration, and import-side summaries
- static `report/` and deployable `report_bundle/`
- run metadata, skip reasons, and session capture

## Input assumptions

- input must be a Seurat `.rds` object or a built-in example keyword
- `RNA` assay is required
- upstream preprocessing, clustering, and cell-type annotation must already be done
- one run performs one `group1 vs group2` comparison
- currently focused on human data

Required config metadata fields:

- `celltype_col`
- `sample_col`
- `group_col`

## Path rules

Relative paths in the config resolve from the config file's directory; absolute paths are used as-is. See [docs/input_contract.md](./docs/input_contract.md) for details.

## Prerequisites

- Docker (Desktop or Engine) installed and running
- bash (native on macOS/Linux; WSL on Windows)

## Docker images

Current wrapper defaults point to Docker Hub images:

- `nayoungpark/r-analysis:v3`
- `nayoungpark/pyscenic-custom:v1`

Pull them before the first run:

```bash
docker pull nayoungpark/r-analysis:v3
docker pull nayoungpark/pyscenic-custom:v1
```

These can be overridden at runtime:

```bash
export SCFLOWREPORT_R_ANALYSIS_IMAGE=nayoungpark/r-analysis:v3
export SCFLOWREPORT_PREP_IMAGE=nayoungpark/r-analysis:v3
export SCFLOWREPORT_PYSCENIC_IMAGE=nayoungpark/pyscenic-custom:v1
```

## Package versions

The pipeline runs across three separate execution environments (two Docker
images, each with more than one conda environment inside, plus one external
pySCENIC container). Full pinned package lists for each are provided for
reproducibility:

- [docs/environment_r_analysis.txt](./docs/environment_r_analysis.txt)
  — main pipeline (`r-analysis` conda env inside `nayoungpark/r-analysis:v3`;
  Seurat 4.4.0, liana, msigdbr, gprofiler2, fgsea, edgeR)
- [docs/environment_r_prepare_seurat.txt](./docs/environment_r_prepare_seurat.txt)
  — `prepare_seurat_object.R` preprocessing step (`base` conda env inside the
  same image; Seurat 5.5.1)
- [docs/environment_pyscenic.txt](./docs/environment_pyscenic.txt)
  — pySCENIC container (`pip freeze`)


## Quick start

### 0. Clone the repository

```bash
git clone https://github.com/ibclab-hub/scFlowReport.git
cd scFlowReport
```

### 1. Prepare a config

Use:

- [config.example.yaml](./config.example.yaml)
- [example/Ifnb/ifnb_config.yaml](./example/Ifnb/ifnb_config.yaml)

### 2. Run the pipeline

```bash
bash run_full_pipeline.sh /path/to/config.yaml 4 0
```

Runs the complete pipeline end-to-end, including the pySCENIC batch step, and bundles everything into `report_bundle.zip`.

`run_full_pipeline.sh` orchestrates several wrapper scripts under the hood (Seurat compatibility preprocessing, containerized R pass, containerized pySCENIC batch). Most users won't need to touch these directly — see [docs/pipeline_wrapper.md](./docs/pipeline_wrapper.md) if you need to run one on its own.

### 3. View the report

**Option A — local server:**

```bash
cd outdir
python3 -m http.server 8000
```

Then open `http://localhost:8000/report_bundle/` in a browser. Port `8000` is just an example — use any free port (e.g. `python3 -m http.server 8080`) and update the URL accordingly.

**Option B — download and open directly:**

Download `report_bundle.zip` from the output directory, unzip it, and open `index.html` in a browser. No server required.

The report includes result visualizations, raw output tables, and download links.


## Built-in examples

Two complementary examples are provided (see [example/README.md](./example/README.md) for full detail):

- `example_ifnb` ([example/Ifnb/ifnb_config.yaml](./example/Ifnb/ifnb_config.yaml))
  - runnable end-to-end using the built-in `example_ifnb` dataset, no external `.rds` file needed
  - good for DEG, enrichment, LIANA, SCENIC export/import, and report checks
  - pseudobulk is expected to skip because only one sample identity exists per group
- Skin dataset ([example/Skin/](./example/Skin/))
  - a complete pre-generated report bundle from a multi-sample skin scRNA-seq dataset, committed to the repository
  - demonstrates the structure, content, and interpretability of a full run without requiring users to execute the workflow locally
  - [view example report](https://ibclab-hub.github.io/scFlowReport/example/Skin/)

## Optional enrichment extensions (opt-in)

A few `enrichment` config options are available but intentionally **not** part of the built-in defaults, so any existing config file continues to behave exactly as before if you don't add them:

- `background_mode` / `background_min_pct` — restrict the g:Profiler over-representation background to genes actually detected in the corresponding cell type, instead of the whole genome (cell-level DEG enrichment only)
- `fgsea_rank_metric` — choose the gene-ranking metric used for FGSEA (`signed_log2fc` by default, or `signed_neg_log10_padj` / `pi_value`)
- `custom_gmt_path` — run FGSEA against a user-supplied GMT file instead of the built-in MSigDB collections

See [docs/config_reference.md](./docs/config_reference.md) for the full parameter descriptions and defaults, and `config.example.yaml` for a commented-out usage example.

## Output layout

Common output subdirectories:

- `figures/`
- `intermediate/`
- `logs/`
- `metadata/`
- `report/`
- `report_bundle/`
- `scenic/`
- `tables/`

See:

- [docs/output_structure.md](./docs/output_structure.md)

## Documentation map

- input contract: [docs/input_contract.md](./docs/input_contract.md)
- wrapper behavior: [docs/pipeline_wrapper.md](./docs/pipeline_wrapper.md)
- output layout: [docs/output_structure.md](./docs/output_structure.md)
- config rules: [docs/config_reference.md](./docs/config_reference.md)
- package versions (reproducibility): [docs/environment_r_analysis.txt](./docs/environment_r_analysis.txt), [docs/environment_r_prepare_seurat.txt](./docs/environment_r_prepare_seurat.txt), [docs/environment_pyscenic.txt](./docs/environment_pyscenic.txt)

## Contact

Questions or issues: qkrskdud0805@gmail.com





## License

This project is licensed under the MIT License.

