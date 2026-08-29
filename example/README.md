# Examples

Two complementary examples are provided for different purposes.

## 1. IFNB: Runnable example

The `ifnb/` directory provides a ready-to-run configuration using the built-in `example_ifnb` dataset. No external Seurat `.rds` file is required.

Run the example from the repository root:

```bash
bash run_full_pipeline.sh example/ifnb/config.yaml 4 0
```

The example covers DEG, enrichment, LIANA, SCENIC, and report generation. Pseudobulk analysis is expected to be skipped because the dataset contains only one sample identity per comparison group.

This example is intended to demonstrate how to execute scFlowReport without preparing an external input dataset.

## 2. Skin: Pre-generated report example

The `skin/report_bundle/` directory contains a complete pre-generated scFlowReport output from a multi-sample skin scRNA-seq dataset.

The bundle includes the static HTML report together with the associated result tables, visualizations, and downloadable analysis outputs.

This example is provided to demonstrate the structure, content, and interpretability of the final scFlowReport output without requiring users to run the workflow locally.

**View the report:** [Skin dataset example report](https://ibclab-hub.github.io/scFlowReport/example/Skin/)

## Path note

Relative paths inside configuration files resolve from the directory containing the configuration file; absolute paths are used as-is.