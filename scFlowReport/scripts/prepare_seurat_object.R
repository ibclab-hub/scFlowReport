#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

usage <- function() {
  cat(
    paste(
      "Usage: Rscript scripts/prepare_seurat_object.R <input_rds> <output_rds> [assay_name]",
      "",
      "Examples",
      "  Rscript scripts/prepare_seurat_object.R object_v5.rds object_v4compatible.rds",
      "  Rscript scripts/prepare_seurat_object.R object.rds object_prepared.rds RNA",
      sep = "\n"
    ),
    "\n"
  )
}

if (length(args) < 2) {
  usage()
  stop("Expected at least 2 arguments: <input_rds> <output_rds>", call. = FALSE)
}

input_rds <- normalizePath(args[[1]], mustWork = FALSE)
output_rds <- normalizePath(args[[2]], mustWork = FALSE)
assay_name <- if (length(args) >= 3) args[[3]] else "RNA"

if (!file.exists(input_rds)) {
  stop("Input RDS file does not exist: ", input_rds, call. = FALSE)
}

output_dir <- dirname(output_rds)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("SeuratObject", quietly = TRUE)) {
  stop("Package 'SeuratObject' is required.", call. = FALSE)
}

if (!requireNamespace("methods", quietly = TRUE)) {
  stop("Package 'methods' is required.", call. = FALSE)
}

readable_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
}

message("[scFlowReport] Seurat prepare started at: ", readable_timestamp())
message("[scFlowReport] Input: ", input_rds)
message("[scFlowReport] Output: ", output_rds)
message("[scFlowReport] Assay: ", assay_name)

obj <- readRDS(input_rds)

if (!inherits(obj, "Seurat")) {
  stop("Input object is not a Seurat object.", call. = FALSE)
}

available_assays <- unique(c(SeuratObject::Assays(obj), names(obj@assays)))
if (!assay_name %in% available_assays) {
  stop(
    "Requested assay '", assay_name, "' was not found. Available assays: ",
    paste(available_assays, collapse = ", "),
    call. = FALSE
  )
}

assay_obj <- obj[[assay_name]]
assay_classes <- class(assay_obj)
is_assay5 <- "Assay5" %in% assay_classes

message("[scFlowReport] Assay classes: ", paste(assay_classes, collapse = ", "))
message("[scFlowReport] Detected Assay5: ", if (is_assay5) "yes" else "no")

converted <- FALSE

if (is_assay5) {
  if (!exists("JoinLayers", where = asNamespace("SeuratObject"), inherits = FALSE) &&
      !exists("JoinLayers", where = asNamespace("Seurat"), inherits = FALSE)) {
    stop(
      "Detected Assay5 but JoinLayers() is not available in the current R environment.",
      call. = FALSE
    )
  }

  join_layers_fn <- NULL
  if (exists("JoinLayers", where = asNamespace("SeuratObject"), inherits = FALSE)) {
    join_layers_fn <- get("JoinLayers", envir = asNamespace("SeuratObject"))
  } else if (requireNamespace("Seurat", quietly = TRUE) &&
             exists("JoinLayers", where = asNamespace("Seurat"), inherits = FALSE)) {
    join_layers_fn <- get("JoinLayers", envir = asNamespace("Seurat"))
  }

  if (is.null(join_layers_fn)) {
    stop("Failed to resolve JoinLayers() for Assay5 conversion.", call. = FALSE)
  }

  message("[scFlowReport] Joining assay layers for '", assay_name, "'")
  obj[[assay_name]] <- join_layers_fn(obj[[assay_name]])

  message("[scFlowReport] Coercing Assay5 -> Assay for '", assay_name, "'")
  obj[[assay_name]] <- methods::as(obj[[assay_name]], Class = "Assay")
  converted <- TRUE
}

saveRDS(obj, output_rds)

message("[scFlowReport] Conversion applied: ", if (converted) "yes" else "no")
message("[scFlowReport] Prepared object saved: ", output_rds)
message("[scFlowReport] Seurat prepare finished at: ", readable_timestamp())
