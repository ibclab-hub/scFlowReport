#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

usage <- function() {
  cat(
    paste(
      "Usage: Rscript scripts/render_full_pipeline_configs.R <base_config> <runtime_dir_container> <runtime_dir_host> <env_file> <host_repo_root> <container_repo_root> <config_dir_host>",
      "",
      "This helper is intended to run inside the r-analysis container.",
      sep = "\n"
    ),
    "\n"
  )
}

if (length(args) < 7) {
  usage()
  stop("Expected 7 arguments.", call. = FALSE)
}

base_config_path <- normalizePath(args[[1]], mustWork = FALSE)
runtime_dir_container <- normalizePath(args[[2]], mustWork = FALSE)
runtime_dir_host <- normalizePath(args[[3]], mustWork = FALSE)
env_file <- normalizePath(args[[4]], mustWork = FALSE)
host_repo_root <- normalizePath(args[[5]], mustWork = FALSE)
container_repo_root <- normalizePath(args[[6]], mustWork = FALSE)
config_dir_host <- normalizePath(args[[7]], mustWork = FALSE)
config_dir_container <- normalizePath(dirname(base_config_path), mustWork = FALSE)

if (!file.exists(base_config_path)) {
  stop("Base config not found: ", base_config_path, call. = FALSE)
}

dir.create(runtime_dir_container, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(env_file), recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("Package 'yaml' is required to read and write configs.", call. = FALSE)
}

raw_config <- yaml::read_yaml(base_config_path)
source(file.path(container_repo_root, "R", "config.R"))

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

map_container_to_host <- function(path, container_root, host_root) {
  if (is.null(path) || length(path) == 0) {
    return(path)
  }

  path <- as.character(path[[1]])
  if (startsWith(path, paste0(container_root, "/")) || identical(path, container_root)) {
    suffix <- substr(path, nchar(container_root) + 1L, nchar(path))
    return(paste0(host_root, suffix))
  }

  path
}

resolve_host_path <- function(path, base_dir, container_root, host_root) {
  if (is.null(path) || length(path) == 0) {
    return(path)
  }

  path <- as.character(path[[1]])
  mapped <- map_container_to_host(path, container_root, host_root)

  if (isTRUE(mapped != path)) {
    return(normalizePath(mapped, mustWork = FALSE))
  }

  if (grepl("^/", path)) {
    return(normalizePath(path, mustWork = FALSE))
  }

  normalizePath(file.path(base_dir, path), mustWork = FALSE)
}

container_output_root <- "/opt/scflowreport_output"
container_input_root <- "/opt/scflowreport_input"

shell_quote <- function(x) {
  x <- as.character(x %||% "")
  paste0("'", gsub("'", "'\"'\"'", x, fixed = TRUE), "'")
}

config <- load_config(base_config_path)
project_name <- as.character(config$project$name %||% "project")
assay_name <- as.character(config$input$assay %||% "RNA")
report_requested <- isTRUE(config$analysis$run_report %||% TRUE)
input_object <- config$input$seurat_object
input_object_raw <- raw_config$input$seurat_object %||% input_object
prepare_required <- !is_example_seurat_keyword(input_object)
scenic_enabled <- if (!is.null(config$analysis$run_scenic)) {
  isTRUE(config$analysis$run_scenic)
} else {
  isTRUE(config$analysis$run_scenic_export %||% TRUE) ||
    isTRUE(config$analysis$run_scenic_import %||% FALSE)
}

output_dir_host <- resolve_host_path(raw_config$project$output_dir %||% config$project$output_dir, config_dir_host, container_repo_root, host_repo_root)
output_dir_container <- container_output_root
scenic_root_host <- file.path(output_dir_host, "scenic")
report_bundle_host <- file.path(output_dir_host, "report_bundle")
report_zip_host <- file.path(output_dir_host, "report_bundle.zip")

prepared_object_container <- if (prepare_required) {
  file.path(output_dir_container, "intermediate", "object_v4compatible.rds")
} else {
  ""
}
prepared_object_host <- if (prepare_required) {
  file.path(output_dir_host, "intermediate", "object_v4compatible.rds")
} else {
  ""
}

input_object_host <- if (prepare_required) {
  resolve_host_path(input_object_raw, config_dir_host, container_repo_root, host_repo_root)
} else {
  ""
}

input_mount_host <- if (!is_example_seurat_keyword(input_object_raw)) {
  normalizePath(dirname(input_object_host), mustWork = FALSE)
} else {
  ""
}

input_object_container <- if (prepare_required) {
  file.path(container_input_root, basename(input_object_host))
} else if (is_example_seurat_keyword(input_object_raw)) {
  input_object
} else {
  file.path(container_input_root, basename(resolve_host_path(input_object_raw, config_dir_host, container_repo_root, host_repo_root)))
}

pass1 <- config
pass1$project$output_dir <- output_dir_container
pass1$input$seurat_object <- if (prepare_required) prepared_object_container else input_object_container
pass1$analysis$run_scenic_export <- scenic_enabled
pass1$analysis$run_scenic_import <- FALSE
pass1$analysis$run_report <- FALSE

pass2 <- config
pass2$project$output_dir <- output_dir_container
pass2$input$seurat_object <- if (prepare_required) prepared_object_container else input_object_container
pass2$analysis$run_overview <- FALSE
pass2$analysis$run_deg <- FALSE
pass2$analysis$run_pseudobulk <- FALSE
pass2$analysis$run_deg_enrichment <- FALSE
pass2$analysis$run_liana <- FALSE
pass2$analysis$run_scenic_export <- FALSE
pass2$analysis$run_scenic_import <- scenic_enabled
pass2$analysis$run_report <- report_requested

pass1_container <- file.path(runtime_dir_container, "config.pass1.yaml")
pass2_container <- file.path(runtime_dir_container, "config.pass2.yaml")
pass1_host <- file.path(runtime_dir_host, "config.pass1.yaml")
pass2_host <- file.path(runtime_dir_host, "config.pass2.yaml")

yaml::write_yaml(pass1, pass1_container)
yaml::write_yaml(pass2, pass2_container)

env_lines <- c(
  paste0("FULLPIPE_PROJECT_NAME=", shell_quote(project_name)),
  paste0("FULLPIPE_ASSAY=", shell_quote(assay_name)),
  paste0("FULLPIPE_PREPARE_REQUIRED=", shell_quote(if (prepare_required) "true" else "false")),
  paste0("FULLPIPE_SCENIC_ENABLED=", shell_quote(if (scenic_enabled) "true" else "false")),
  paste0("FULLPIPE_INPUT_OBJECT_HOST=", shell_quote(input_object_host)),
  paste0("FULLPIPE_INPUT_MOUNT_HOST=", shell_quote(input_mount_host)),
  paste0("FULLPIPE_PREPARED_OBJECT_HOST=", shell_quote(prepared_object_host)),
  paste0("FULLPIPE_OUTPUT_DIR_HOST=", shell_quote(output_dir_host)),
  paste0("FULLPIPE_OUTPUT_DIR_CONTAINER=", shell_quote(output_dir_container)),
  paste0("FULLPIPE_SCENIC_ROOT_HOST=", shell_quote(scenic_root_host)),
  paste0("FULLPIPE_REPORT_BUNDLE_HOST=", shell_quote(report_bundle_host)),
  paste0("FULLPIPE_REPORT_ZIP_HOST=", shell_quote(report_zip_host)),
  paste0("FULLPIPE_PASS1_CONFIG_HOST=", shell_quote(pass1_host)),
  paste0("FULLPIPE_PASS2_CONFIG_HOST=", shell_quote(pass2_host)),
  paste0("FULLPIPE_REPORT_REQUESTED=", shell_quote(if (report_requested) "true" else "false"))
)

writeLines(env_lines, con = env_file)

message("[scFlowReport] Full-pipeline config bundle created")
message("[scFlowReport] pass1 config: ", pass1_host)
message("[scFlowReport] pass2 config: ", pass2_host)
message("[scFlowReport] output dir (host): ", output_dir_host)
message("[scFlowReport] prepare required: ", if (prepare_required) "yes" else "no")
