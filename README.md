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

## Quick start

### 0. Clone the repository

```bash
git clone https://github.com/nayoung9/scFlowReport.git
cd scFlowReport
```

### 1. Prepare a config

Use:

- [config.example.yaml](./config.example.yaml)
- [example/ifnb_config.yaml](./example/ifnb_config.yaml)

### 2. Run the pipeline

```bash
bash run_full_pipeline.sh /path/to/config.yaml 4 0
```

Runs the complete pipeline end-to-end, including the pySCENIC batch step, and bundles everything into `report_bundle.zip`.

### 3. View the report

```bash
cd outdir
python3 -m http.server 8000
```

Then open `http://localhost:8000/report_bundle/` in a browser. The report includes result visualizations, raw output tables, and download links.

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

`run_full_pipeline.sh` orchestrates several wrapper scripts under the hood (Seurat compatibility preprocessing, containerized R pass, containerized pySCENIC batch). Most users won't need to touch these directly — see [docs/pipeline_wrapper.md](./docs/pipeline_wrapper.md) if you need to run one on its own.

## Built-in examples

- `example_ifnb`
  - preferred built-in example for broad smoke tests
  - good for DEG, enrichment, LIANA, SCENIC export/import, and report checks
  - pseudobulk is expected to skip because only one sample identity exists per group
  - [view example report](https://nayoung9.github.io/scFlowReport/example/report_bundle/)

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

## Contact

Questions or issues: qkrskdud0805@gmail.com





## License

This project is licensed under the MIT License.

Copyright (c) 2026 [Nayoung Park/Konkuk University]

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.