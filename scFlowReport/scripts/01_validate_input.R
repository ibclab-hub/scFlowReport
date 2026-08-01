#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript scripts/01_validate_input.R <config.yaml>", call. = FALSE)
}

repo_root <- normalizePath(file.path(getwd()), mustWork = TRUE)
config_path <- normalizePath(args[[1]], mustWork = FALSE)

source(file.path(repo_root, "R", "config.R"))
source(file.path(repo_root, "R", "validation.R"))
source(file.path(repo_root, "R", "overview.R"))

config <- load_config(config_path)
validated <- validate_pipeline_inputs(config, repo_root = repo_root)
initialize_results_scaffold(validated$config, validated$seurat)
generate_overview_outputs(validated$seurat, validated$config)

message("[scFlowReport] Input validation and overview summary completed successfully")
