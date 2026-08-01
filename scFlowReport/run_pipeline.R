#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript run_pipeline.R <config.yaml>", call. = FALSE)
}

config_path <- normalizePath(args[[1]], mustWork = FALSE)
repo_root <- normalizePath(getwd(), mustWork = TRUE)

source(file.path(repo_root, "R", "config.R"))
source(file.path(repo_root, "R", "validation.R"))
source(file.path(repo_root, "R", "overview.R"))
source(file.path(repo_root, "R", "deg.R"))
source(file.path(repo_root, "R", "pseudobulk.R"))
source(file.path(repo_root, "R", "enrichment_deg.R"))
source(file.path(repo_root, "R", "plotting_deg.R"))
source(file.path(repo_root, "R", "plotting_enrichment_deg.R"))
source(file.path(repo_root, "R", "scenic.R"))
source(file.path(repo_root, "R", "scenic_import.R"))
source(file.path(repo_root, "R", "liana.R"))
source(file.path(repo_root, "R", "liana_postprocess.R"))
source(file.path(repo_root, "R", "plotting_liana.R"))

format_runtime_seconds <- function(seconds) {
  if (!is.finite(seconds) || is.na(seconds)) {
    return("NA")
  }

  if (seconds < 60) {
    return(sprintf("%.1fs", seconds))
  }

  minutes <- floor(seconds / 60)
  remainder <- seconds %% 60
  sprintf("%dm %.1fs", minutes, remainder)
}

run_pipeline_step <- function(step_name, fn) {
  started_at <- Sys.time()
  message(
    "[scFlowReport] STEP_START | step=", step_name,
    " | started_at=", format(started_at, "%Y-%m-%d %H:%M:%S %Z")
  )

  result <- tryCatch(
    fn(),
    error = function(e) {
      finished_at <- Sys.time()
      elapsed <- as.numeric(difftime(finished_at, started_at, units = "secs"))
      message(
        "[scFlowReport] STEP_END | step=", step_name,
        " | status=failed",
        " | finished_at=", format(finished_at, "%Y-%m-%d %H:%M:%S %Z"),
        " | elapsed=", format_runtime_seconds(elapsed),
        " | reason=", conditionMessage(e)
      )
      stop(e)
    }
  )

  finished_at <- Sys.time()
  elapsed <- as.numeric(difftime(finished_at, started_at, units = "secs"))
  status <- if (isFALSE(result)) "skipped" else "completed"

  message(
    "[scFlowReport] STEP_END | step=", step_name,
    " | status=", status,
    " | finished_at=", format(finished_at, "%Y-%m-%d %H:%M:%S %Z"),
    " | elapsed=", format_runtime_seconds(elapsed)
  )

  invisible(result)
}

build_static_report <- function(config, repo_root) {
  if (is.null(config$analysis$run_report) || !isTRUE(config$analysis$run_report)) {
    message("[scFlowReport] Static report generation skipped by config")
    return(invisible(FALSE))
  }

  report_script <- file.path(repo_root, "scripts", "build_demo_report.py")
  if (!file.exists(report_script)) {
    warning("Report builder script not found: ", report_script)
    return(invisible(FALSE))
  }

  python_bin <- Sys.which("python3")
  if (!nzchar(python_bin)) {
    warning("python3 not found in PATH. Skipping static report generation.")
    return(invisible(FALSE))
  }

  output_dir <- normalizePath(config$project$output_dir, mustWork = TRUE)
  args <- c(
    report_script,
    "--source-dir", output_dir,
    "--target-dir", output_dir,
    "--no-copy-source",
    "--no-include-mock-preview"
  )

  result <- system2(python_bin, args = args, stdout = TRUE, stderr = TRUE)
  status <- attr(result, "status")
  if (length(result) > 0) {
    writeLines(result)
  }
  if (!is.null(status) && status != 0) {
    warning("Static report generation failed with exit code ", status)
    return(invisible(FALSE))
  }

  message("[scFlowReport] Static report pages generated")
  message("[scFlowReport] Report directory: ", file.path(output_dir, "report"))
  message("[scFlowReport] Deployable bundle: ", file.path(output_dir, "report_bundle"))
  invisible(TRUE)
}

pipeline_started_at <- Sys.time()
message("[scFlowReport] Starting pipeline")
message("[scFlowReport] Config: ", config_path)
message("[scFlowReport] Pipeline started at: ", format(pipeline_started_at, "%Y-%m-%d %H:%M:%S %Z"))

config <- load_config(config_path)
validated <- validate_pipeline_inputs(config, repo_root = repo_root)

run_pipeline_step("initialize_results_scaffold", function() {
  initialize_results_scaffold(validated$config, validated$seurat)
  TRUE
})
run_pipeline_step("overview", function() {
  generate_overview_outputs(validated$seurat, validated$config)
  TRUE
})
run_pipeline_step("deg_findmarkers", function() {
  run_deg_findmarkers(validated$seurat, validated$config)
  TRUE
})
run_pipeline_step("pseudobulk_edger", function() {
  run_pseudobulk_edger(validated$seurat, validated$config)
  TRUE
})
run_pipeline_step("deg_enrichment", function() {
  run_deg_enrichment(validated$config)
  TRUE
})
run_pipeline_step("deg_plots", function() {
  generate_deg_plots(validated$seurat, validated$config)
  TRUE
})
run_pipeline_step("deg_enrichment_plots", function() {
  generate_deg_enrichment_plots(validated$config)
  TRUE
})
run_pipeline_step("scenic_export", function() {
  export_scenic_inputs(validated$seurat, validated$config)
  TRUE
})
run_pipeline_step("scenic_import", function() {
  run_scenic_import(validated$seurat, validated$config)
  TRUE
})
run_pipeline_step("liana_run", function() {
  run_liana_per_group(validated$seurat, validated$config)
  TRUE
})
run_pipeline_step("liana_postprocess", function() {
  run_liana_postprocess(validated$config)
  TRUE
})
run_pipeline_step("liana_plots", function() {
  generate_liana_plots(validated$config)
  TRUE
})
run_pipeline_step("liana_enrichment_plots", function() {
  generate_liana_enrichment_plots(validated$config)
  TRUE
})
run_pipeline_step("static_report", function() {
  build_static_report(validated$config, validated$repo_root)
})

pipeline_finished_at <- Sys.time()
pipeline_elapsed <- as.numeric(difftime(pipeline_finished_at, pipeline_started_at, units = "secs"))
message("[scFlowReport] Pipeline validation and execution complete")
message("[scFlowReport] Output directory: ", validated$config$project$output_dir)
message("[scFlowReport] Pipeline finished at: ", format(pipeline_finished_at, "%Y-%m-%d %H:%M:%S %Z"))
message("[scFlowReport] Total elapsed: ", format_runtime_seconds(pipeline_elapsed))
message("[scFlowReport] Pipeline completed successfully")
