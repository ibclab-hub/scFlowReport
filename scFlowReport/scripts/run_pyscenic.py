#!/usr/bin/env python3
"""
scFlowReport pySCENIC runner
============================

Expected project structure under <project_output_dir>/scenic:
  SCENIC_input/   -> exported cells x genes matrices
  SCENIC_output/  -> per-cell-type pySCENIC results
  logs/           -> wrapper logs

Databases are expected under the directory specified by
SCFLOWREPORT_SCENIC_DB_DIR or config-managed deployment notes.
"""

import argparse
import inspect
import logging
import os
import sys
import time

import numpy as np
import pandas as pd


logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
)
log = logging.getLogger("scFlowReport-pySCENIC")


def parse_args():
    parser = argparse.ArgumentParser(description="Run pySCENIC for one cell type")
    parser.add_argument("--cell-type", required=True)
    root_group = parser.add_mutually_exclusive_group(required=True)
    root_group.add_argument("--project-output-dir")
    root_group.add_argument("--scenic-root-dir")
    parser.add_argument("--n-workers", type=int, default=4)
    parser.add_argument("--subsample", type=int, default=0)
    return parser.parse_args()


def resolve_scenic_root(project_output_dir: str | None, scenic_root_dir: str | None) -> str:
    if scenic_root_dir:
        return os.path.abspath(scenic_root_dir)
    return os.path.join(os.path.abspath(project_output_dir), "scenic")


def get_paths(project_output_dir: str | None, scenic_root_dir: str | None, cell_type: str):
    scenic_root = resolve_scenic_root(project_output_dir, scenic_root_dir)
    input_dir = os.path.join(scenic_root, "SCENIC_input")
    output_dir = os.path.join(scenic_root, "SCENIC_output", cell_type)
    db_dir = os.environ.get("SCFLOWREPORT_SCENIC_DB_DIR", "")

    if not db_dir:
        sys.exit("  [ERROR] SCFLOWREPORT_SCENIC_DB_DIR is not set.")

    return {
        "scenic_root": scenic_root,
        "input_dir": input_dir,
        "output_dir": output_dir,
        "db_dir": db_dir,
        "expr_csv": os.path.join(input_dir, f"{cell_type}_exprMat.csv"),
        "feather_db": os.path.join(db_dir, "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"),
        "motif_annot": os.path.join(db_dir, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"),
        "tf_list": os.path.join(db_dir, "allTFs_hg38.txt"),
    }


def check_file(label: str, path: str):
    if not os.path.isfile(path):
        sys.exit(f"  [ERROR] {label} not found: {path}")


def load_expression_matrix(expr_csv: str, subsample: int = 0) -> pd.DataFrame:
    log.info(f"Loading expression matrix: {expr_csv}")
    ex_matrix = pd.read_csv(expr_csv, index_col=0)
    ex_matrix.index = ex_matrix.index.astype(str).str.strip()
    ex_matrix.columns = ex_matrix.columns.astype(str).str.strip()

    dup = ex_matrix.columns.duplicated().sum()
    if dup > 0:
        log.warning(f"Dropping {dup} duplicate gene names")
        ex_matrix = ex_matrix.loc[:, ~ex_matrix.columns.duplicated(keep="first")]

    if subsample > 0 and ex_matrix.shape[0] > subsample:
        log.info(f"Subsampling cells: {ex_matrix.shape[0]} -> {subsample}")
        np.random.seed(42)
        keep = np.random.choice(ex_matrix.index, subsample, replace=False)
        ex_matrix = ex_matrix.loc[keep, :]

    ex_matrix = ex_matrix.loc[:, (ex_matrix > 0).any(axis=0)]
    log.info(f"Matrix shape for pySCENIC: {ex_matrix.shape[0]} cells x {ex_matrix.shape[1]} genes")
    return ex_matrix


def load_tf_names(tf_list_file: str) -> list:
    with open(tf_list_file) as handle:
        return [line.strip() for line in handle if line.strip()]


def run_grnboost2(ex_matrix: pd.DataFrame, tf_list_file: str, n_workers: int):
    from arboreto.algo import grnboost2

    tf_names = load_tf_names(tf_list_file)
    tf_overlap = sorted(set(ex_matrix.columns).intersection(tf_names))
    log.info(
        "TF overlap with expression matrix: %s / %s",
        len(tf_overlap),
        len(tf_names),
    )
    if len(tf_overlap) == 0:
        preview_genes = ", ".join(ex_matrix.columns[:10])
        raise ValueError(
            "Intersection of expression genes and TF list is empty. "
            "Check gene identifier format (for example HGNC symbols vs Ensembl IDs) "
            f"and matrix orientation. First expression genes: {preview_genes}"
        )

    log.info("Running GRNBoost2")
    t0 = time.time()
    candidate_kwargs = {
        "expression_data": ex_matrix,
        "tf_names": tf_names,
        "verbose": True,
        "client_or_address": "local",
        "n_estimators": 100,
        "max_depth": 5,
        "n_workers": n_workers,
    }

    accepted_params = inspect.signature(grnboost2).parameters
    run_kwargs = {
        key: value for key, value in candidate_kwargs.items() if key in accepted_params
    }

    skipped_params = sorted(set(candidate_kwargs) - set(run_kwargs))
    if skipped_params:
        log.info(
            "GRNBoost2 implementation does not accept: %s",
            ", ".join(skipped_params),
        )

    adjacencies = grnboost2(**run_kwargs)
    log.info(f"GRNBoost2 done in {(time.time() - t0)/60:.1f} min")
    return adjacencies


def run_cistarget(ex_matrix: pd.DataFrame, adjacencies: pd.DataFrame, feather_db: str, motif_annot: str, n_workers: int):
    from pyscenic.prune import prune2df
    from pyscenic.utils import modules_from_adjacencies, load_motifs

    log.info("Running cisTarget pruning")
    t0 = time.time()
    modules = list(modules_from_adjacencies(adjacencies, ex_matrix))
    accepted_params = inspect.signature(prune2df).parameters
    if "modules" not in accepted_params:
        raise TypeError("Unsupported prune2df signature: missing 'modules' parameter.")

    run_kwargs = {"modules": modules}

    ranked_db_param = None
    for candidate in ("dbs", "rnkdbs"):
        if candidate in accepted_params:
            ranked_db_param = candidate
            run_kwargs[candidate] = [feather_db]
            break
    if ranked_db_param is None:
        raise TypeError("Unsupported prune2df signature: missing ranked database parameter (expected one of: dbs, rnkdbs).")

    motif_param = None
    for candidate in ("motif_annotations_fname", "motif_annotations", "annotations_fname"):
        if candidate in accepted_params:
            motif_param = candidate
            run_kwargs[candidate] = motif_annot
            break
    if motif_param is None:
        raise TypeError("Unsupported prune2df signature: missing motif annotation parameter.")

    optional_kwargs = {
        "rho_threshold_drop": True,
        "n_workers": n_workers,
    }
    for key, value in optional_kwargs.items():
        if key in accepted_params:
            run_kwargs[key] = value

    candidate_keys = {"modules", "dbs", "rnkdbs", "motif_annotations_fname", "motif_annotations", "annotations_fname", "rho_threshold_drop", "n_workers"}
    skipped_params = sorted(candidate_keys - set(run_kwargs))
    if skipped_params:
        log.info(
            "prune2df implementation does not accept: %s",
            ", ".join(skipped_params),
        )

    regulons_df = prune2df(**run_kwargs)
    regulons = load_motifs(regulons_df, feather_db, motif_annot)
    log.info(f"cisTarget done in {(time.time() - t0)/60:.1f} min")
    return regulons, regulons_df


def run_aucell(ex_matrix: pd.DataFrame, regulons: list, n_workers: int):
    from pyscenic.aucell import aucell

    log.info("Running AUCell")
    t0 = time.time()
    auc_mtx = aucell(ex_matrix, regulons, n_workers=n_workers, seed=42)
    log.info(f"AUCell done in {(time.time() - t0)/60:.1f} min")
    return auc_mtx


def save_results(cell_type: str, output_dir: str, adjacencies, regulons, regulons_df, auc_mtx):
    os.makedirs(output_dir, exist_ok=True)

    adj_path = os.path.join(output_dir, f"{cell_type}_adjacencies.csv")
    reg_path = os.path.join(output_dir, f"{cell_type}_regulons.csv")
    auc_path = os.path.join(output_dir, f"{cell_type}_aucell_matrix.csv")
    sum_path = os.path.join(output_dir, f"{cell_type}_regulon_summary.csv")

    adjacencies.to_csv(adj_path, index=False)
    regulons_df.to_csv(reg_path, index=False)
    auc_mtx.to_csv(auc_path)

    summary = []
    for reg in regulons:
        summary.append(
            {
                "regulon": reg.name,
                "tf": reg.transcription_factor,
                "n_targets": len(reg.genes),
                "score": reg.score if hasattr(reg, "score") else None,
            }
        )
    summary_df = pd.DataFrame(summary).sort_values("n_targets", ascending=False)
    summary_df.to_csv(sum_path, index=False)
    return summary_df


def main():
    args = parse_args()
    cell_type = args.cell_type
    paths = get_paths(args.project_output_dir, args.scenic_root_dir, cell_type)

    check_file("Expression matrix", paths["expr_csv"])
    check_file("Motif ranking DB", paths["feather_db"])
    check_file("Motif annotations", paths["motif_annot"])
    check_file("TF list", paths["tf_list"])

    os.makedirs(paths["output_dir"], exist_ok=True)

    ex_matrix = load_expression_matrix(paths["expr_csv"], subsample=args.subsample)
    adjacencies = run_grnboost2(ex_matrix, paths["tf_list"], args.n_workers)
    regulons, regulons_df = run_cistarget(
        ex_matrix,
        adjacencies,
        paths["feather_db"],
        paths["motif_annot"],
        args.n_workers,
    )
    auc_mtx = run_aucell(ex_matrix, regulons, args.n_workers)
    save_results(cell_type, paths["output_dir"], adjacencies, regulons, regulons_df, auc_mtx)

    log.info("pySCENIC completed successfully")


if __name__ == "__main__":
    main()
