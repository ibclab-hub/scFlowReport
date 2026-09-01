#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import html
import json
import math
import os
import shutil
import tempfile
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SOURCE_DIR = ROOT / "results" / "demo_project"
DEFAULT_TARGET_DIR = ROOT / "results" / "demo_project_copy"
SOURCE_DIR = DEFAULT_SOURCE_DIR
TARGET_DIR = DEFAULT_TARGET_DIR
REPORT_DIR = TARGET_DIR / "report"
BUNDLE_DIR = TARGET_DIR / "report_bundle"


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_tsv_first(paths: Iterable[Path]) -> list[dict[str, str]]:
    for path in paths:
        if path.exists():
            return read_tsv(path)
    return []


def read_kv_text(path: Path) -> dict[str, str]:
    data: dict[str, str] = {}
    if not path.exists():
        return data
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            data[key.strip()] = value.strip()
        elif ":" in line:
            key, value = line.split(":", 1)
            data[key.strip()] = value.strip()
    return data


def safe_float(value: object, default: float = 0.0) -> float:
    if value is None:
        return default
    if isinstance(value, (int, float)):
        if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
            return default
        return float(value)

    text = str(value).strip()
    if not text or text.upper() in {"NA", "NAN", "NULL", "NONE", "INF", "-INF"}:
        return default

    try:
        parsed = float(text)
    except (TypeError, ValueError):
        return default

    if math.isnan(parsed) or math.isinf(parsed):
        return default
    return parsed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build static report pages and a deployable bundle for a project output directory."
    )
    parser.add_argument(
        "--source-dir",
        default=str(DEFAULT_SOURCE_DIR),
        help="Directory containing pipeline outputs to read from.",
    )
    parser.add_argument(
        "--target-dir",
        default=str(DEFAULT_TARGET_DIR),
        help="Directory where report and report_bundle should be written.",
    )
    copy_group = parser.add_mutually_exclusive_group()
    copy_group.add_argument(
        "--copy-source",
        dest="copy_source",
        action="store_true",
        help="Copy source-dir into target-dir before building reports.",
    )
    copy_group.add_argument(
        "--no-copy-source",
        dest="copy_source",
        action="store_false",
        help="Build reports directly inside target-dir without copying source-dir first.",
    )
    parser.set_defaults(copy_source=None)
    mock_group = parser.add_mutually_exclusive_group()
    mock_group.add_argument(
        "--include-mock-preview",
        dest="include_mock_preview",
        action="store_true",
        help="Create synthetic SCENIC and LIANA preview assets when real outputs are not ready.",
    )
    mock_group.add_argument(
        "--no-include-mock-preview",
        dest="include_mock_preview",
        action="store_false",
        help="Do not create synthetic preview assets.",
    )
    parser.set_defaults(include_mock_preview=True)
    return parser.parse_args()


def ensure_copy(copy_source: bool) -> None:
    if copy_source:
        shutil.copytree(SOURCE_DIR, TARGET_DIR, dirs_exist_ok=True)
    else:
        TARGET_DIR.mkdir(parents=True, exist_ok=True)


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def reset_dir(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def create_mock_outputs(cell_types: list[str]) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    scenic_rows: list[dict[str, str]] = []
    liana_rows: list[dict[str, str]] = []

    for idx, cell_type in enumerate(cell_types):
        scenic_rows.extend(
            [
                {
                    "cell_type": cell_type,
                    "regulon": "SOX9",
                    "mean_auc": f"{0.84 - idx * 0.03:.2f}",
                    "target_genes": "COL2A1,COL11A1,ACAN",
                    "evidence": "synthetic_preview",
                },
                {
                    "cell_type": cell_type,
                    "regulon": "STAT3",
                    "mean_auc": f"{0.76 - idx * 0.02:.2f}",
                    "target_genes": "CXCL8,IL6,SOCS3",
                    "evidence": "synthetic_preview",
                },
                {
                    "cell_type": cell_type,
                    "regulon": "IRF1",
                    "mean_auc": f"{0.68 - idx * 0.02:.2f}",
                    "target_genes": "IFI6,ISG15,OAS1",
                    "evidence": "synthetic_preview",
                },
            ]
        )
        liana_rows.extend(
            [
                {
                    "sender": cell_type,
                    "receiver": "Myeloid",
                    "ligand_receptor": "CXCL12-CXCR4",
                    "consensus_score": f"{0.88 - idx * 0.03:.2f}",
                    "evidence": "synthetic_preview",
                },
                {
                    "sender": "Myeloid",
                    "receiver": cell_type,
                    "ligand_receptor": "SPP1-CD44",
                    "consensus_score": f"{0.81 - idx * 0.02:.2f}",
                    "evidence": "synthetic_preview",
                },
                {
                    "sender": cell_type,
                    "receiver": "T_cell",
                    "ligand_receptor": "TGFB1-TGFBR2",
                    "consensus_score": f"{0.73 - idx * 0.02:.2f}",
                    "evidence": "synthetic_preview",
                },
            ]
        )

    write_tsv(
        TARGET_DIR / "tables" / "scenic" / "mock_regulon_summary.tsv",
        scenic_rows,
        ["cell_type", "regulon", "mean_auc", "target_genes", "evidence"],
    )
    write_tsv(
        TARGET_DIR / "tables" / "liana" / "mock_interactions.tsv",
        liana_rows,
        ["sender", "receiver", "ligand_receptor", "consensus_score", "evidence"],
    )

    (TARGET_DIR / "figures" / "liana").mkdir(parents=True, exist_ok=True)
    (TARGET_DIR / "figures" / "scenic").mkdir(parents=True, exist_ok=True)
    return scenic_rows, liana_rows


def copy_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def copy_tree_contents(src_dir: Path, dst_dir: Path, suffixes: tuple[str, ...] | None = None) -> None:
    if not src_dir.exists():
        return
    for path in src_dir.rglob("*"):
        if not path.is_file():
            continue
        if path.name.startswith("."):
            continue
        if suffixes is not None and path.suffix.lower() not in suffixes:
            continue
        copy_file(path, dst_dir / path.relative_to(src_dir))


def candidate_celltype_tokens(cell_type: str) -> list[str]:
    base = cell_type.strip()
    variants = [
        base,
        base.replace("/", "_"),
        base.replace("/", ""),
        base.replace(" ", ""),
        base.replace(" ", "_"),
        base.replace("/", "_").replace(" ", "_"),
        base.replace("/", "_").replace(" ", ""),
    ]
    out: list[str] = []
    seen: set[str] = set()
    for value in variants:
        if value and value not in seen:
            seen.add(value)
            out.append(value)
    return out


def find_figure_relative_path(subdir: str, prefix: str, cell_type: str) -> str | None:
    figure_dir = TARGET_DIR / "figures" / subdir
    if not figure_dir.exists():
        return None
    for token in candidate_celltype_tokens(cell_type):
        candidate = figure_dir / f"{prefix}_{token}.png"
        if candidate.exists():
            return str(candidate.relative_to(TARGET_DIR))
    return None


def first_existing_figure_relative_path(candidates: list[str]) -> str | None:
    for relative_path in candidates:
        if relative_path is None:
            continue
        if (TARGET_DIR / relative_path).exists():
            return relative_path
    return None


def first_existing_relative_path(candidates: Iterable[Path]) -> str | None:
    for candidate in candidates:
        if candidate.exists():
            return str(candidate.relative_to(TARGET_DIR))
    return None


def get_overview_umap_relative_path(kind: str) -> str | None:
    return first_existing_relative_path(
        [
            TARGET_DIR / "figures" / "overviewUMAP" / f"umap_by_{kind}.png",
            BUNDLE_DIR / "assets" / "figures" / "overviewUMAP" / f"umap_by_{kind}.png",
        ]
    )


def find_figure_relative_path_multi(subdirs: list[str], prefix: str, cell_type: str) -> str | None:
    roots = [TARGET_DIR / "figures", BUNDLE_DIR / "assets" / "figures"]
    for root in roots:
        for subdir in subdirs:
            figure_dir = root / subdir
            if not figure_dir.exists():
                continue
            for token in candidate_celltype_tokens(cell_type):
                candidate = figure_dir / f"{prefix}_{token}.png"
                if candidate.exists():
                    return str(candidate.relative_to(TARGET_DIR))
    return None


def find_directional_figure_relative_path_multi(
    subdirs: list[str],
    prefix: str,
    cell_type: str,
    direction: str,
    suffix: str = "dotplot",
) -> str | None:
    roots = [TARGET_DIR / "figures", BUNDLE_DIR / "assets" / "figures"]
    for root in roots:
        for subdir in subdirs:
            figure_dir = root / subdir
            if not figure_dir.exists():
                continue
            for token in candidate_celltype_tokens(cell_type):
                candidate = figure_dir / f"{prefix}_{token}_{direction}_{suffix}.png"
                if candidate.exists():
                    return str(candidate.relative_to(TARGET_DIR))
    return None


def stage_bundle_assets(previous_assets_dir: Path | None = None) -> None:
    reset_dir(BUNDLE_DIR)
    (BUNDLE_DIR / "assets").mkdir(parents=True, exist_ok=True)
    copy_tree_contents(TARGET_DIR / "figures", BUNDLE_DIR / "assets" / "figures", suffixes=(".png", ".svg", ".pdf"))
    copy_tree_contents(TARGET_DIR / "tables", BUNDLE_DIR / "assets" / "tables", suffixes=(".tsv", ".csv", ".txt"))
    copy_tree_contents(TARGET_DIR / "metadata", BUNDLE_DIR / "assets" / "metadata", suffixes=(".tsv", ".txt", ".yaml", ".yml", ".json"))
    copy_tree_contents(TARGET_DIR / "logs", BUNDLE_DIR / "assets" / "logs", suffixes=(".txt", ".log"))
    if previous_assets_dir and previous_assets_dir.exists():
        for path in previous_assets_dir.rglob("*"):
            if not path.is_file():
                continue
            relative = path.relative_to(previous_assets_dir)
            destination = BUNDLE_DIR / "assets" / relative
            if destination.exists():
                continue
            copy_file(path, destination)


def fmt_int(value: str | int | float) -> str:
    try:
        return f"{int(float(value)):,}"
    except (TypeError, ValueError):
        return str(value)


def fmt_float(value: str | int | float, digits: int = 2) -> str:
    try:
        return f"{float(value):.{digits}f}"
    except (TypeError, ValueError):
        return str(value)


def nice_label(text: str) -> str:
    return text.replace("_", " ")


def relative_link(from_dir: Path, to_path: Path) -> str:
    return os.path.relpath(to_path, start=from_dir)


def get_top_deg_rows(rows: list[dict[str, str]], cell_type: str, direction: str, limit: int = 8) -> list[dict[str, str]]:
    filtered = [row for row in rows if row.get("cell_type") == cell_type and row.get("direction") == direction]
    filtered.sort(key=lambda row: abs(safe_float(row.get("log2FC"), default=0.0)), reverse=True)
    return filtered[:limit]


def get_top_enrichment_rows(
    rows: list[dict[str, str]],
    cell_type: str,
    direction: str | None = None,
    limit: int = 8,
) -> list[dict[str, str]]:
    filtered = [row for row in rows if row.get("cell_type") == cell_type]
    if direction is not None:
        filtered = [row for row in filtered if row.get("direction") == direction]
    filtered.sort(
        key=lambda row: (
            safe_float(row.get("adjusted_p_value"), default=1.0),
            -abs(safe_float(row.get("normalized_enrichment_score", row.get("intersection_size")), default=0.0)),
        )
    )
    return filtered[:limit]


def detect_liana_groups() -> list[str]:
    liana_dir = TARGET_DIR / "tables" / "liana"
    if not liana_dir.exists():
        return []
    groups: set[str] = set()
    for path in liana_dir.glob("liana_*_aggregate.tsv"):
        stem = path.name.removeprefix("liana_").removesuffix("_aggregate.tsv")
        if stem:
            groups.add(stem)
    for path in liana_dir.glob("liana_*_raw.tsv"):
        stem = path.name.removeprefix("liana_").removesuffix("_raw.tsv")
        if stem:
            groups.add(stem)
    return sorted(groups)


def detect_liana_figure_assets() -> dict[str, object]:
    figure_dir = TARGET_DIR / "figures" / "liana"
    assets: dict[str, object] = {
        "by_group": {},
        "global": {},
    }
    if not figure_dir.exists():
        return assets

    grouped_prefixes = {
        "liana_heatmap_": "heatmap",
        "liana_circos_": "circos",
        "liana_top_pairs_": "top_pairs",
    }
    global_names = {
        "liana_interaction_counts_by_group.png": "interaction_counts",
        "liana_interaction_difference_heatmap.png": "interaction_difference_heatmap",
    }

    for path in sorted(figure_dir.glob("*")):
        if not path.is_file():
            continue
        if path.name in global_names:
            assets["global"][global_names[path.name]] = str(path.relative_to(TARGET_DIR))
            continue
        for prefix, figure_key in grouped_prefixes.items():
            if path.name.startswith(prefix) and path.suffix.lower() == ".png":
                group = path.stem.removeprefix(prefix)
                if group:
                    group_assets = assets["by_group"].setdefault(group, {})
                    group_assets[figure_key] = str(path.relative_to(TARGET_DIR))
                break

    return assets


def detect_liana_compare_assets() -> dict[str, object]:
    figures_dir = TARGET_DIR / "figures"
    assets: dict[str, object] = {
        "figures": {},
        "tables": {},
        "metadata": {},
    }
    figure_names = {
        "liana_gprofiler_group1_specific_ligand_dotplot.png": "group1_specific_ligand",
        "liana_gprofiler_group1_specific_receptor_dotplot.png": "group1_specific_receptor",
        "liana_gprofiler_group2_specific_ligand_dotplot.png": "group2_specific_ligand",
        "liana_gprofiler_group2_specific_receptor_dotplot.png": "group2_specific_receptor",
        "liana_gprofiler_shared_prioritized_ligand_dotplot.png": "shared_prioritized_ligand",
        "liana_gprofiler_shared_prioritized_receptor_dotplot.png": "shared_prioritized_receptor",
    }
    table_paths = {
        "comparative_interactions": TARGET_DIR / "tables" / "liana" / "liana_comparative_interactions.tsv",
        "enrichment_gene_sets": TARGET_DIR / "tables" / "liana" / "liana_enrichment_gene_sets.tsv",
        "gprofiler": TARGET_DIR / "tables" / "enrichment" / "liana" / "liana_gprofiler.tsv",
    }
    metadata_paths = {
        "comparative_summary": TARGET_DIR / "metadata" / "liana_comparative_summary.tsv",
        "enrichment_run_summary": TARGET_DIR / "metadata" / "liana_enrichment_run_summary.tsv",
        "enrichment_skips": TARGET_DIR / "metadata" / "liana_enrichment_skips.tsv",
    }

    if figures_dir.exists():
        for path in figures_dir.rglob("*.png"):
            key = figure_names.get(path.name)
            if key:
                assets["figures"][key] = str(path.relative_to(TARGET_DIR))

    for key, path in table_paths.items():
        if path.exists():
            assets["tables"][key] = str(path.relative_to(TARGET_DIR))

    for key, path in metadata_paths.items():
        if path.exists():
            assets["metadata"][key] = str(path.relative_to(TARGET_DIR))

    return assets


def get_top_liana_aggregate_rows(rows: list[dict[str, str]], limit: int = 20) -> list[dict[str, str]]:
    ranked = list(rows)
    ranked.sort(
        key=lambda row: (
            safe_float(row.get("aggregate_rank"), default=1.0),
            safe_float(row.get("mean_rank"), default=999999.0),
        )
    )
    return ranked[:limit]


def get_top_liana_raw_rows(rows: list[dict[str, str]], limit: int = 20) -> list[dict[str, str]]:
    ranked = list(rows)
    ranked.sort(
        key=lambda row: (
            -safe_float(row.get("natmi.edge_specificity"), default=0.0),
            -safe_float(row.get("connectome.weight_sc"), default=0.0),
            safe_float(row.get("cellphonedb.pvalue"), default=1.0),
        )
    )
    return ranked[:limit]


def sanitize_report_token(value: str) -> str:
    sanitized = "".join(char if char.isalnum() or char in {"-", "_"} else "_" for char in value)
    while "__" in sanitized:
        sanitized = sanitized.replace("__", "_")
    return sanitized.strip("_") or "item"


def build_download_groups(mode: str) -> list[tuple[str, dict[str, list[Path]]]]:
    base_dir = BUNDLE_DIR / "assets" if mode == "bundle" else TARGET_DIR

    def is_ignored_download_path(path: Path, relative: Path) -> bool:
        parts = (path.name, *relative.parts)
        return any(part.startswith(".") or part.startswith("._") for part in parts)

    def grouped_files(root_name: str, recursive: bool = True) -> dict[str, list[Path]]:
        root = base_dir / root_name
        grouped: dict[str, list[Path]] = {}
        if not root.exists():
            return grouped
        pattern = root.rglob("*") if recursive else root.glob("*")
        for path in sorted(pattern):
            if not path.is_file():
                continue
            relative = path.relative_to(root)
            if is_ignored_download_path(path, relative):
                continue
            if len(relative.parts) == 1:
                bucket = "root"
            elif relative.parts[0] == "enrichment" and len(relative.parts) > 2:
                bucket = f"{relative.parts[0]}/{relative.parts[1]}"
            else:
                bucket = relative.parts[0]
            grouped.setdefault(bucket, []).append(path)
        return grouped

    groups = [
        ("Tables", grouped_files("tables")),
        ("Figures", grouped_files("figures")),
        ("Metadata", grouped_files("metadata", recursive=False)),
        ("Logs", grouped_files("logs", recursive=False)),
    ]
    return groups


def render_download_list(current_page: Path, files: Iterable[Path]) -> str:
    items = []
    for file_path in files:
        rel = relative_link(current_page.parent, file_path)
        label_base = BUNDLE_DIR / "assets" if file_path.is_relative_to(BUNDLE_DIR / "assets") else TARGET_DIR
        items.append(
            f'<li><a href="{html.escape(rel)}">{html.escape(str(file_path.relative_to(label_base)))}</a></li>'
        )
    return "".join(items)


def nice_download_label(text: str) -> str:
    return text.replace("/", " / ").replace("_", " ")


def detect_bundle_zip() -> Path | None:
    return TARGET_DIR / "report_bundle.zip"


def classify_download_files(section_title: str, subgroup: str, files: list[Path]) -> dict[str, list[Path]]:
    mappings: dict[tuple[str, str], list[tuple[str, str]]] = {
        ("Tables", "scenic"): [
            ("scenic_regulon_summary_", "Regulon summaries"),
            ("scenic_aucell_group_summary_", "AUCell group summaries"),
            ("scenic_adjacency_summary_", "Adjacency summaries"),
            ("scenic_regulon_differential_filtered", "Filtered differential regulons"),
            ("scenic_regulon_differential_full", "Full differential regulons"),
            ("scenic_target_gene_sets", "Target gene sets"),
            ("scenic_import_manifest", "Import manifests"),
            ("scenic_export_manifest", "Export manifests"),
        ],
        ("Tables", "enrichment/scenic"): [
            ("scenic_gprofiler", "g:Profiler enrichment tables"),
        ],
    }

    rules = mappings.get((section_title, subgroup), [])
    if not rules:
        return {"All files": files}

    grouped: dict[str, list[Path]] = {}
    remaining: list[Path] = []
    for file_path in files:
        matched = False
        for prefix, label in rules:
            if file_path.name.startswith(prefix):
                grouped.setdefault(label, []).append(file_path)
                matched = True
                break
        if not matched:
            remaining.append(file_path)
    if remaining:
        grouped["Other files"] = remaining
    return grouped


def render_download_section(current_page: Path, section_title: str, grouped_files: dict[str, list[Path]], open_by_default: bool = False) -> str:
    if not grouped_files:
        return f"""
        <details class="card disclosure"{' open' if open_by_default else ''}>
          <summary>
            <span>{html.escape(section_title)}</span>
            <span class="summary-note">No files detected</span>
          </summary>
          <div class="disclosure-body">
            <p class="small">No files were available in this category for the current run.</p>
          </div>
        </details>
        """

    total_files = sum(len(files) for files in grouped_files.values())
    body_parts: list[str] = []
    for subgroup, files in grouped_files.items():
        label = "Project root files" if subgroup == "root" else nice_download_label(subgroup)
        nested_groups = classify_download_files(section_title, subgroup, files)
        nested_html: str
        if len(nested_groups) == 1 and "All files" in nested_groups:
            nested_html = f"<ul>{render_download_list(current_page, files)}</ul>"
        else:
            nested_bits: list[str] = []
            for nested_label, nested_files in nested_groups.items():
                nested_bits.append(
                    f"""
                    <details class="nested-disclosure">
                      <summary>
                        <span class="nested-label">{html.escape(nested_label)}</span>
                        <span class="summary-note">{fmt_int(len(nested_files))} files</span>
                      </summary>
                      <div class="nested-disclosure-body">
                        <ul>{render_download_list(current_page, nested_files)}</ul>
                      </div>
                    </details>
                    """
                )
            nested_html = f'<div class="download-subsections">{"".join(nested_bits)}</div>'
        body_parts.append(
            f"""
            <div class="download-subgroup">
              <h3>{html.escape(label)}</h3>
              <p class="table-caption">{fmt_int(len(files))} file{'s' if len(files) != 1 else ''}</p>
              {nested_html}
            </div>
            """
        )

    return f"""
    <details class="card disclosure"{' open' if open_by_default else ''}>
      <summary>
        <span>{html.escape(section_title)}</span>
        <span class="summary-note">{fmt_int(total_files)} files</span>
      </summary>
      <div class="disclosure-body">
        {''.join(body_parts)}
      </div>
    </details>
    """


def asset_link(mode: str, relative_path: str) -> str:
    if relative_path.startswith("report_bundle/assets/"):
        if mode == "bundle":
            return relative_path.removeprefix("report_bundle/")
        return f"../{relative_path}"
    if mode == "bundle":
        return f"assets/{relative_path}"
    return f"../{relative_path}"


def asset_link_or_none(mode: str, relative_path: str | None) -> str | None:
    if relative_path is None:
        return None
    return asset_link(mode, relative_path)


def render_liana_subnav(active: str) -> str:
    tabs = [
        ("Group view", "liana.html", "group"),
        ("Compare view", "liana_compare.html", "compare"),
    ]
    links = "".join(
        f'<a class="subnav-link{" active" if key == active else ""}" href="{href}">{label}</a>'
        for label, href, key in tabs
    )
    return f'<div class="subnav">{links}</div>'


def render_page(
    title: str,
    nav_key: str,
    body: str,
    page_note: str = "",
    nav_disabled: set[str] | None = None,
) -> str:
    nav_disabled = nav_disabled or set()
    nav_items = [
        ("Overview", "index.html", "overview"),
        ("DEG", "deg.html", "deg"),
        ("Pseudobulk", "pseudobulk.html", "pseudobulk"),
        ("SCENIC", "scenic.html", "scenic"),
        ("LIANA", "liana.html", "liana"),
        ("Downloads", "downloads.html", "downloads"),
    ]
    nav_parts: list[str] = []
    for label, href, key in nav_items:
        classes = ["nav-link"]
        attrs = [f'href="{href}"']
        if key == nav_key:
            classes.append("active")
        if key in nav_disabled:
            classes.append("disabled")
            attrs = ['aria-disabled="true"', 'tabindex="-1"']
        nav_parts.append(f'<a class="{" ".join(classes)}" {" ".join(attrs)}>{label}</a>')
    nav_html = "".join(nav_parts)
    note_html = f'<div class="page-note">{page_note}</div>' if page_note else ""
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>{html.escape(title)}</title>
  <style>
    :root {{
      --bg: #f5f1eb;
      --panel: #fffdfa;
      --panel-2: #f8f3ec;
      --ink: #1f2937;
      --muted: #667085;
      --line: #e6ded1;
      --accent: #155e75;
      --accent-soft: #d5edf3;
      --warm: #9a3412;
      --ok: #166534;
      --warn: #92400e;
      --preview: #7c2d12;
      --shadow: 0 18px 44px rgba(49, 32, 16, 0.08);
      --radius: 22px;
      --radius-sm: 16px;
      --mono: "SFMono-Regular", Consolas, "Liberation Mono", monospace;
      --sans: "Helvetica Neue", Helvetica, Arial, sans-serif;
      --serif: "Iowan Old Style", "Palatino Linotype", "Book Antiqua", Georgia, serif;
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      color: var(--ink);
      font-family: var(--sans);
      background:
        radial-gradient(circle at top left, rgba(21, 94, 117, 0.08), transparent 28%),
        radial-gradient(circle at top right, rgba(154, 52, 18, 0.08), transparent 22%),
        linear-gradient(180deg, #f7f4ef 0%, #f1ebe3 100%);
    }}
    a {{ color: var(--accent); text-decoration: none; }}
    a:hover {{ text-decoration: underline; }}
    .shell {{
      width: min(1240px, calc(100% - 32px));
      margin: 24px auto 48px;
    }}
    .topbar {{
      display: flex;
      justify-content: space-between;
      align-items: center;
      gap: 16px;
      padding: 18px 22px;
      border: 1px solid var(--line);
      border-radius: 999px;
      background: rgba(255, 253, 250, 0.92);
      box-shadow: var(--shadow);
      position: sticky;
      top: 14px;
      z-index: 10;
      backdrop-filter: blur(12px);
    }}
    .brand {{
      display: flex;
      align-items: center;
      gap: 12px;
      font-size: 13px;
      text-transform: uppercase;
      letter-spacing: 0.08em;
      color: var(--muted);
    }}
    .brand-mark {{
      width: 12px;
      height: 12px;
      border-radius: 999px;
      background: linear-gradient(135deg, var(--accent), #0f766e);
    }}
    .nav {{
      display: flex;
      flex-wrap: wrap;
      gap: 8px;
    }}
    .nav-link {{
      padding: 10px 14px;
      border-radius: 999px;
      color: var(--muted);
      border: 1px solid transparent;
    }}
    .nav-link.active {{
      color: var(--panel);
      background: linear-gradient(90deg, var(--accent), #0f766e);
      box-shadow: 0 10px 24px rgba(21, 94, 117, 0.18);
    }}
    .nav-link.disabled {{
      color: #98a2b3;
      background: rgba(238, 242, 246, 0.82);
      border-color: #e5e7eb;
      pointer-events: none;
      cursor: default;
      box-shadow: none;
    }}
    .hero {{
      margin-top: 18px;
      padding: 36px;
      border-radius: 32px;
      border: 1px solid var(--line);
      background:
        linear-gradient(135deg, rgba(255, 255, 255, 0.92), rgba(252, 247, 240, 0.96)),
        repeating-linear-gradient(90deg, rgba(31, 41, 55, 0.02) 0, rgba(31, 41, 55, 0.02) 1px, transparent 1px, transparent 18px);
      box-shadow: var(--shadow);
    }}
    .eyebrow {{
      display: inline-flex;
      gap: 8px;
      align-items: center;
      padding: 7px 11px;
      border-radius: 999px;
      background: var(--accent-soft);
      color: var(--accent);
      font-size: 12px;
      font-weight: 700;
      text-transform: uppercase;
      letter-spacing: 0.08em;
    }}
    h1, h2, h3 {{
      font-family: var(--serif);
      letter-spacing: -0.02em;
    }}
    h1 {{
      margin: 16px 0 12px;
      font-size: clamp(34px, 5vw, 58px);
      line-height: 0.98;
      max-width: 900px;
    }}
    .subtitle {{
      margin: 0;
      max-width: 820px;
      color: var(--muted);
      font-size: 17px;
      line-height: 1.7;
    }}
    .page-note {{
      margin-top: 16px;
      padding: 14px 16px;
      border-radius: var(--radius-sm);
      border: 1px solid #f0d7cc;
      background: #fff5ef;
      color: var(--preview);
      font-size: 14px;
      line-height: 1.6;
    }}
    .grid {{
      display: grid;
      gap: 18px;
      margin-top: 18px;
    }}
    .grid.cols-4 {{ grid-template-columns: repeat(4, minmax(0, 1fr)); }}
    .grid.cols-3 {{ grid-template-columns: repeat(3, minmax(0, 1fr)); }}
    .grid.cols-2 {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
    .card {{
      padding: 22px;
      border-radius: var(--radius);
      border: 1px solid var(--line);
      background: rgba(255, 253, 250, 0.88);
      box-shadow: var(--shadow);
    }}
    .card-span-2 {{
      grid-column: span 2;
    }}
    .card h2, .card h3 {{
      margin: 0 0 10px;
      font-size: 22px;
    }}
    .card p {{
      margin: 0;
      color: var(--muted);
      line-height: 1.6;
    }}
    .metric-label {{
      font-size: 12px;
      font-weight: 700;
      text-transform: uppercase;
      letter-spacing: 0.08em;
      color: var(--muted);
    }}
    .metric-value {{
      display: block;
      margin-top: 8px;
      font-size: 32px;
      font-family: var(--serif);
      font-weight: 700;
    }}
    .metric-note {{
      display: block;
      margin-top: 6px;
      color: var(--muted);
      font-size: 13px;
    }}
    .status {{
      display: inline-flex;
      align-items: center;
      justify-content: center;
      min-width: 132px;
      padding: 10px 16px;
      border-radius: 18px;
      font-size: 12px;
      font-weight: 700;
      text-transform: uppercase;
      letter-spacing: 0.08em;
      line-height: 1;
      white-space: nowrap;
    }}
    .status.ready {{
      background: #eaf8ef;
      color: var(--ok);
    }}
    .status.preview {{
      background: #fff1e7;
      color: var(--warn);
    }}
    .status.unavailable {{
      background: #eef2f6;
      color: #475467;
    }}
    .module-item.is-disabled {{
      opacity: 0.82;
    }}
    .module-item.is-disabled h3 {{
      color: var(--ink);
    }}
    .module-item-link.is-disabled {{
      pointer-events: none;
      cursor: default;
      text-decoration: none;
      color: inherit;
    }}
    .module-item-link.is-disabled:hover .module-item {{
      border-color: var(--line);
      box-shadow: none;
      transform: none;
    }}
    .module-list {{
      display: grid;
      gap: 14px;
      margin-top: 16px;
    }}
    .module-item {{
      display: flex;
      justify-content: space-between;
      gap: 16px;
      padding: 16px 18px;
      border-radius: var(--radius-sm);
      border: 1px solid var(--line);
      background: var(--panel-2);
    }}
    .module-item h3 {{
      margin: 0 0 6px;
      font-size: 18px;
    }}
    .module-item p {{
      margin: 0;
      color: var(--muted);
      font-size: 14px;
      line-height: 1.6;
      max-width: 520px;
    }}
    .module-item-link {{
      display: block;
      color: inherit;
      text-decoration: none;
    }}
    .module-item-link:hover {{
      text-decoration: none;
    }}
    .module-item-link:hover .module-item {{
      border-color: #d5c8b5;
      box-shadow: 0 14px 28px rgba(49, 32, 16, 0.08);
      transform: translateY(-1px);
    }}
    .module-item-link h3 {{
      color: var(--accent);
    }}
    .pill-list {{
      display: flex;
      flex-wrap: wrap;
      gap: 10px;
      margin-top: 14px;
    }}
    .pill {{
      display: inline-flex;
      align-items: center;
      padding: 8px 12px;
      border-radius: 999px;
      background: var(--panel-2);
      border: 1px solid var(--line);
      color: var(--ink);
      font-size: 13px;
    }}
    .subnav {{
      display: flex;
      flex-wrap: wrap;
      gap: 10px;
      margin-top: 18px;
    }}
    .subnav-link {{
      display: inline-flex;
      align-items: center;
      justify-content: center;
      padding: 10px 14px;
      border-radius: 999px;
      border: 1px solid var(--line);
      background: rgba(255, 253, 250, 0.9);
      color: var(--muted);
      font-size: 13px;
      font-weight: 700;
      letter-spacing: 0.04em;
      text-decoration: none;
    }}
    .subnav-link.active {{
      color: var(--panel);
      background: linear-gradient(90deg, var(--accent), #0f766e);
      border-color: transparent;
      box-shadow: 0 10px 24px rgba(21, 94, 117, 0.18);
    }}
    .figure {{
      overflow: hidden;
      padding: 0;
    }}
    .figure img {{
      display: block;
      width: 100%;
      height: auto;
      background: #fff;
    }}
    .figure-meta {{
      padding: 18px 20px;
    }}
    .section-head {{
      display: flex;
      justify-content: space-between;
      align-items: end;
      gap: 16px;
      margin-bottom: 14px;
    }}
    .section-head p {{
      margin: 0;
      color: var(--muted);
      line-height: 1.6;
    }}
    .section-divider {{
      margin: 26px 0 14px;
      padding-top: 18px;
      border-top: 1px solid var(--line);
    }}
    .section-divider h2 {{
      margin: 0 0 8px;
      font-size: 28px;
    }}
    .section-divider p {{
      margin: 0;
      color: var(--muted);
      line-height: 1.6;
      max-width: 760px;
    }}
    .selector-row {{
      display: flex;
      flex-wrap: wrap;
      gap: 14px;
      align-items: center;
      margin-bottom: 16px;
    }}
    .stack {{
      display: grid;
      gap: 18px;
      margin-top: 18px;
    }}
    select {{
      appearance: none;
      min-width: 220px;
      padding: 12px 14px;
      border-radius: 14px;
      border: 1px solid var(--line);
      background: var(--panel);
      color: var(--ink);
      font: inherit;
    }}
    table {{
      width: 100%;
      border-collapse: collapse;
      font-size: 14px;
    }}
    th, td {{
      padding: 12px 10px;
      border-bottom: 1px solid var(--line);
      text-align: left;
      vertical-align: top;
      overflow-wrap: anywhere;
      word-break: break-word;
    }}
    th {{
      font-size: 12px;
      text-transform: uppercase;
      letter-spacing: 0.08em;
      color: var(--muted);
    }}
    .table-scroll {{
      overflow-x: auto;
      overflow-y: auto;
      max-width: 100%;
      border: 1px solid var(--line);
      border-radius: var(--radius-sm);
      background: var(--panel);
    }}
    .table-scroll table {{
      min-width: 100%;
      margin: 0;
    }}
    .table-caption {{
      margin: 0 0 14px;
      color: var(--muted);
      font-size: 13px;
      line-height: 1.6;
    }}
    .plot-frame {{
      display: flex;
      align-items: center;
      justify-content: center;
      overflow: auto;
      max-width: 100%;
      max-height: 460px;
      padding: 14px;
      border: 1px solid var(--line);
      border-radius: var(--radius-sm);
      background: rgba(255, 255, 255, 0.92);
    }}
    .plot-frame img {{
      display: block;
      width: 100%;
      max-width: 100%;
      height: auto;
      max-height: 430px;
      object-fit: contain;
      margin: 0 auto;
    }}
    .figure-disclosure summary {{
      font-size: 20px;
    }}
    details.disclosure {{
      padding: 0;
      overflow: hidden;
    }}
    details.disclosure[open] {{
      padding-bottom: 22px;
    }}
    details.disclosure summary {{
      display: flex;
      justify-content: space-between;
      align-items: center;
      gap: 16px;
      padding: 22px;
      cursor: pointer;
      list-style: none;
      font-family: var(--serif);
      font-size: 22px;
      font-weight: 700;
    }}
    details.disclosure summary::-webkit-details-marker {{
      display: none;
    }}
    .summary-note {{
      font-family: var(--sans);
      font-size: 12px;
      font-weight: 700;
      text-transform: uppercase;
      letter-spacing: 0.08em;
      color: var(--muted);
    }}
    .disclosure-body {{
      padding: 0 22px;
    }}
    .mono {{
      font-family: var(--mono);
      font-size: 13px;
    }}
    .download-groups {{
      display: grid;
      gap: 18px;
      margin-top: 18px;
    }}
    .download-subgroup + .download-subgroup {{
      margin-top: 18px;
      padding-top: 18px;
      border-top: 1px solid var(--line);
    }}
    .download-subgroup h3 {{
      margin: 0 0 4px;
      font-size: 20px;
      line-height: 1.2;
    }}
    .download-subsections {{
      display: grid;
      gap: 2px;
    }}
    .nested-disclosure {{
      border: 0;
      border-radius: 0;
      background: transparent;
      overflow: visible;
    }}
    .nested-disclosure summary {{
      display: flex;
      justify-content: space-between;
      align-items: center;
      gap: 12px;
      padding: 6px 0;
      cursor: pointer;
      list-style: none;
      font-size: 12px;
      font-weight: 500;
    }}
    .nested-disclosure summary::-webkit-details-marker {{
      display: none;
    }}
    .nested-label {{
      display: inline-flex;
      align-items: center;
      gap: 6px;
    }}
    .nested-label::before {{
      content: "▶";
      font-size: 9px;
      color: var(--muted);
      transform: translateY(-1px);
    }}
    .nested-disclosure .summary-note {{
      font-size: 10px;
      letter-spacing: 0.04em;
    }}
    .nested-disclosure[open] .nested-label::before {{
      content: "▼";
    }}
    .nested-disclosure-body {{
      padding: 0 0 6px 16px;
    }}
    .download-groups ul {{
      margin: 14px 0 0;
      padding-left: 18px;
    }}
    .download-groups li {{
      margin: 8px 0;
      line-height: 1.5;
    }}
    .split {{
      display: grid;
      grid-template-columns: 1.15fr 0.85fr;
      gap: 18px;
    }}
    .bars {{
      display: grid;
      gap: 12px;
    }}
    .bar-row {{
      display: grid;
      grid-template-columns: 140px 1fr 54px;
      gap: 10px;
      align-items: center;
      font-size: 14px;
    }}
    .track {{
      height: 12px;
      border-radius: 999px;
      overflow: hidden;
      background: #e8e0d5;
    }}
    .fill {{
      height: 100%;
      border-radius: 999px;
      background: linear-gradient(90deg, var(--accent), #0f766e);
    }}
    .small {{
      font-size: 13px;
      color: var(--muted);
      line-height: 1.6;
    }}
    @media (max-width: 980px) {{
      .grid.cols-4, .grid.cols-3, .grid.cols-2, .split {{
        grid-template-columns: 1fr;
      }}
      .card-span-2 {{
        grid-column: auto;
      }}
      .topbar {{
        border-radius: 28px;
        align-items: start;
        flex-direction: column;
      }}
    }}
  </style>
  <script>
  function toFiniteNumber(value) {{
    if (value === null || value === undefined || value === '') {{
      return null;
    }}
    const numeric = Number(value);
    return Number.isFinite(numeric) ? numeric : null;
  }}

  function formatDisplayValue(value, key = '') {{
    if (value === null || value === undefined || value === '') {{
      return '';
    }}
    const keyText = String(key || '').toLowerCase();
    const numeric = toFiniteNumber(value);
    if (numeric === null) {{
      return String(value);
    }}

    if (
      keyText.includes('adjusted_p') ||
      keyText.includes('p_value') ||
      keyText === 'pval' ||
      keyText.includes('qvalue') ||
      keyText.includes('fdr')
    ) {{
      if (numeric === 0) {{
        return '0';
      }}
      if (Math.abs(numeric) < 0.01 || Math.abs(numeric) >= 1000) {{
        return numeric.toExponential(2);
      }}
      return numeric.toFixed(2);
    }}

    if (
      keyText.startsWith('n_') ||
      keyText.endsWith('_count') ||
      keyText.includes('cells') ||
      keyText.includes('count') ||
      keyText.includes('size') ||
      keyText.includes('rank')
    ) {{
      if (Number.isInteger(numeric)) {{
        return numeric.toLocaleString();
      }}
      return numeric.toFixed(2);
    }}

    if (Number.isInteger(numeric)) {{
      return numeric.toLocaleString();
    }}

    if (Math.abs(numeric) >= 1000 || Math.abs(numeric) < 0.01) {{
      return numeric.toExponential(2);
    }}

    return numeric.toFixed(2);
  }}
  </script>
</head>
<body>
  <div class="shell">
    <div class="topbar">
      <div class="brand">
        <span class="brand-mark"></span>
      <span>scFlowReport static report</span>
      </div>
      <nav class="nav">{nav_html}</nav>
    </div>
    {body}
  </div>
</body>
</html>
"""


def page_hero(title: str, subtitle: str, page_note: str = "") -> str:
    note_html = f'<div class="page-note">{page_note}</div>' if page_note else ""
    return f"""
    <section class="hero">
      <span class="eyebrow">Static analysis report</span>
      <h1>{html.escape(title)}</h1>
      <p class="subtitle">{html.escape(subtitle)}</p>
      {note_html}
    </section>
    """


def render_overview(data: dict[str, object], mode: str) -> str:
    summary = data["project_summary"][0]
    run_info = data["run_info"]
    eligibility = data["eligibility"]
    ready_cell_types = [row["cell_type"] for row in eligibility if row.get("deg_eligible") == "TRUE"]
    pseudobulk_ready_cell_types = [row["cell_type"] for row in eligibility if row.get("pseudobulk_eligible") == "TRUE"]
    deg_cell_count = len(ready_cell_types)
    pseudobulk_cell_count = len(pseudobulk_ready_cell_types)
    has_deg = deg_cell_count > 0 and len(data["deg_summary"]) > 0
    has_pseudobulk = pseudobulk_cell_count > 0 and (
        len(data["pb_rows"]) > 0
        or len(data["pb_count_summary"]) > 0
        or len(data["pb_design_summary"]) > 0
        or len(data["pb_fgsea_rows"]) > 0
    )
    has_scenic = data["has_mock_preview"] or (TARGET_DIR / "tables" / "scenic" / "scenic_export_manifest.tsv").exists()
    has_liana = len(data["liana_groups"]) > 0 or data["has_mock_preview"]
    overview_figures = data["figures"].get("overview", {})
    overview_celltype_umap = overview_figures.get("celltype", {}).get(mode)
    overview_group_umap = overview_figures.get("group", {}).get(mode)
    has_overview_umap = bool(overview_celltype_umap or overview_group_umap)
    total_cell_types = len(eligibility)
    group1 = html.escape(run_info.get("group1", "?"))
    group2 = html.escape(run_info.get("group2", "?"))
    deg_marker_total = sum(int(float(row.get("n_markers", "0") or 0)) for row in data["deg_summary"])
    ranked_cell_types = sorted(
        eligibility,
        key=lambda row: int(float(row.get("n_cells_group1", "0") or 0)) + int(float(row.get("n_cells_group2", "0") or 0)),
        reverse=True,
    )
    celltype_spread_labels = []
    for row in ranked_cell_types:
        total_cells = int(float(row.get("n_cells_group1", "0") or 0)) + int(float(row.get("n_cells_group2", "0") or 0))
        celltype_spread_labels.append(f"{row['cell_type']} ({fmt_int(total_cells)})")
    pseudobulk_reasons = sorted({row.get("pseudobulk_reason", "") for row in eligibility if row.get("pseudobulk_reason")})
    pseudobulk_reason = pseudobulk_reasons[0] if pseudobulk_reasons else "No pseudobulk-specific reason was recorded."
    module_cards: list[str] = []

    if has_deg:
        module_cards.append(
            """
          <a class="module-item-link" href="deg.html">
            <div class="module-item">
              <div>
                <h3>Differential expression</h3>
                <p>Cell-type-resolved marker analysis with figures, summary tables, and enrichment results.</p>
              </div>
              <span class="status ready">Ready</span>
            </div>
          </a>
            """
        )

    pseudobulk_status = "Ready" if has_pseudobulk else "Unavailable"
    pseudobulk_class = "ready" if has_pseudobulk else "unavailable"
    pseudobulk_text = (
        "Sample-aware differential expression with count, design, and enrichment summaries for eligible cell types."
        if has_pseudobulk
        else f"Pseudobulk reporting is not available for this run because replicate requirements were not met. {pseudobulk_reason}"
    )
    pseudobulk_link_class = "module-item-link" if has_pseudobulk else "module-item-link is-disabled"
    pseudobulk_item_class = "module-item" if has_pseudobulk else "module-item is-disabled"
    pseudobulk_link_attrs = "" if has_pseudobulk else 'aria-disabled="true" tabindex="-1"'
    module_cards.append(
        f"""
          <a class="{pseudobulk_link_class}" href="pseudobulk.html" {pseudobulk_link_attrs}>
            <div class="{pseudobulk_item_class}">
              <div>
                <h3>Pseudobulk</h3>
                <p>{html.escape(pseudobulk_text)}</p>
              </div>
              <span class="status {pseudobulk_class}">{pseudobulk_status}</span>
            </div>
          </a>
        """
    )

    if has_scenic:
        scenic_status = "Preview" if data["has_mock_preview"] else "Ready"
        scenic_class = "preview" if data["has_mock_preview"] else "ready"
        scenic_text = (
            "Preview layout only. Synthetic content is shown until SCENIC outputs are fully wired."
            if data["has_mock_preview"]
            else "SCENIC outputs are present and can be reviewed from the dedicated page."
        )
        module_cards.append(
            f"""
          <a class="module-item-link" href="scenic.html">
            <div class="module-item">
              <div>
                <h3>SCENIC</h3>
                <p>{html.escape(scenic_text)}</p>
              </div>
              <span class="status {scenic_class}">{scenic_status}</span>
            </div>
          </a>
            """
        )

    if has_liana:
        liana_status = "Ready" if len(data["liana_groups"]) > 0 else "Preview"
        liana_class = "ready" if len(data["liana_groups"]) > 0 else "preview"
        liana_text = (
            "Group-aware LIANA report with summary figures, ranked interaction tables, and downloadable full exports."
            if len(data["liana_groups"]) > 0
            else "Preview layout only. Interaction panels are shown without finalized LIANA outputs."
        )
        module_cards.append(
            f"""
          <a class="module-item-link" href="liana.html">
            <div class="module-item">
              <div>
                <h3>LIANA</h3>
                <p>{html.escape(liana_text)}</p>
              </div>
              <span class="status {liana_class}">{liana_status}</span>
            </div>
          </a>
            """
        )

    page_note = (
        "Overview, DEG, and pseudobulk use run outputs. SCENIC and LIANA remain synthetic in this preview build."
        if data["has_mock_preview"]
        else "This report is generated directly from the run output directory."
    )
    body = page_hero(
        "Single-cell results report.",
        "This landing page summarizes the run and routes into module-specific detail pages.",
        page_note,
    )
    body += f"""
    <section class="grid cols-4">
      <article class="card">
        <span class="metric-label">Project</span>
        <span class="metric-value">{html.escape(summary['project_name'])}</span>
        <span class="metric-note">{html.escape(summary['species'])} · {html.escape(summary['assay'])}</span>
      </article>
      <article class="card">
        <span class="metric-label">Cells in object</span>
        <span class="metric-value">{fmt_int(summary['seurat_cells_total'])}</span>
        <span class="metric-note">{fmt_int(summary['seurat_features_total'])} features</span>
      </article>
      <article class="card">
        <span class="metric-label">Comparison scope</span>
        <span class="metric-value">{fmt_int(summary['comparison_cells_total'])}</span>
        <span class="metric-note">{html.escape(summary['comparison_name'])}</span>
      </article>
      <article class="card">
        <span class="metric-label">Eligible cell types</span>
        <span class="metric-value">{len(ready_cell_types)}</span>
        <span class="metric-note">{fmt_int(summary['n_samples_in_comparison'])} samples across groups {html.escape(run_info.get('group1', '?'))} and {html.escape(run_info.get('group2', '?'))}</span>
      </article>
    </section>
    <section class="grid cols-2">
      <article class="card">
        <div class="section-head">
          <div>
            <h2>Available modules</h2>
            <p>Use this section to open module-specific pages. Cards reflect whether each module is ready, preview-only, or unavailable for this run.</p>
          </div>
        </div>
        <div class="module-list">
          {"".join(module_cards)}
        </div>
      </article>
      <article class="card">
        <div class="section-head">
          <div>
            <h2>Run summary</h2>
            <p>This section summarizes what ran successfully and suggests where to start reviewing results.</p>
          </div>
        </div>
        <div class="pill-list">
          <span class="pill">Started: <span class="mono" style="margin-left:6px;">{html.escape(run_info.get('pipeline_started', 'unknown'))}</span></span>
          <span class="pill">Comparison: {html.escape(summary['comparison_name'])}</span>
          <span class="pill">Groups: {group1} vs {group2}</span>
          <span class="pill">Cell-type scope: {html.escape(summary['celltype_scope'])}</span>
        </div>
        <table style="margin-top:18px;">
          <tbody>
            <tr><th>DEG readiness</th><td>{deg_cell_count}/{total_cell_types} cell types passed DEG eligibility and produced {fmt_int(deg_marker_total)} marker hits in total.</td></tr>
            <tr><th>Pseudobulk readiness</th><td>{pseudobulk_cell_count}/{total_cell_types} cell types met pseudobulk replicate requirements. {html.escape(pseudobulk_reason)}</td></tr>
            <tr><th>Cell-type composition</th><td>{html.escape(", ".join(celltype_spread_labels)) if celltype_spread_labels else "No cell-type composition summary available."}</td></tr>
            <tr><th>Recommended entry</th><td>{"Start with the DEG page for cell-type-resolved marker review." if has_deg else "Open the module pages below to review the outputs available for this run."}</td></tr>
          </tbody>
        </table>
      </article>
    </section>
    """
    if has_overview_umap:
        celltype_block = (
            f"""
        <article class="card figure">
          <img src="{overview_celltype_umap}" alt="Overview UMAP colored by cell type" />
          <div class="figure-meta">
            <h2>Cell-type landscape</h2>
            <p>Annotated UMAP colored by cell-type labels to summarize the composition used for downstream analysis.</p>
          </div>
        </article>
            """
            if overview_celltype_umap
            else """
        <article class="card">
          <h2>Cell-type landscape</h2>
          <p class="small">No cell-type-colored overview UMAP is available for this run.</p>
        </article>
            """
        )
        group_block = (
            f"""
        <article class="card figure">
          <img src="{overview_group_umap}" alt="Overview UMAP colored by group" />
          <div class="figure-meta">
            <h2>Group distribution</h2>
            <p>The same embedding colored by comparison group so overlap and separation can be assessed before opening module-specific pages.</p>
          </div>
        </article>
            """
            if overview_group_umap
            else """
        <article class="card">
          <h2>Group distribution</h2>
          <p class="small">No group-colored overview UMAP is available for this run.</p>
        </article>
            """
        )
        body += f"""
    <section class="grid cols-2">
      {celltype_block}
      {group_block}
    </section>
        """
    return render_page("Demo project copy overview", "overview", body, nav_disabled=data.get("nav_disabled"))


def render_deg(data: dict[str, object], mode: str) -> str:
    summary = data["project_summary"][0]
    eligibility = data["eligibility"]
    deg_rows = data["deg_rows"]
    deg_gprofiler_rows = data["deg_gprofiler_rows"]
    deg_fgsea_rows = data["deg_fgsea_rows"]
    cell_types = [row["cell_type"] for row in eligibility]
    options = "".join(f'<option value="{html.escape(cell)}">{html.escape(cell)}</option>' for cell in cell_types)
    panels = []
    for cell_type in cell_types:
        up_rows = get_top_deg_rows(deg_rows, cell_type, "up_in_group1")
        down_rows = get_top_deg_rows(deg_rows, cell_type, "up_in_group2")
        gprof_up_rows = get_top_enrichment_rows(deg_gprofiler_rows, cell_type, "up_in_group1")
        gprof_down_rows = get_top_enrichment_rows(deg_gprofiler_rows, cell_type, "up_in_group2")
        fgsea_rows = get_top_enrichment_rows(deg_fgsea_rows, cell_type, None)
        markers = [row for row in data["deg_summary"] if row["cell_type"] == cell_type]
        marker_count = markers[0]["n_markers"] if markers else "0"
        volcano = asset_link_or_none(mode, find_figure_relative_path("deg_findMarkers", "findmarkers_volcano", cell_type))
        heatmap = asset_link_or_none(mode, find_figure_relative_path("deg_findMarkers", "findmarkers_heatmap", cell_type))
        gprof_up = asset_link_or_none(mode, find_figure_relative_path("deg_findMarkers_enrichment", "deg_findmarkers_gprofiler", f"{cell_type}_up_in_group1_dotplot"))
        gprof_down = asset_link_or_none(mode, find_figure_relative_path("deg_findMarkers_enrichment", "deg_findmarkers_gprofiler", f"{cell_type}_up_in_group2_dotplot"))
        fgsea = asset_link_or_none(mode, find_figure_relative_path("deg_findMarkers_enrichment", "deg_findmarkers_fgsea", f"{cell_type}_nes_barplot"))
        panels.append(
            {
                "cell_type": cell_type,
                "marker_count": marker_count,
                "group1_cells": next((row["n_cells_group1"] for row in eligibility if row["cell_type"] == cell_type), "0"),
                "group2_cells": next((row["n_cells_group2"] for row in eligibility if row["cell_type"] == cell_type), "0"),
                "volcano": volcano,
                "heatmap": heatmap,
                "has_volcano": volcano is not None,
                "has_heatmap": heatmap is not None,
                "gprof_up": gprof_up,
                "gprof_down": gprof_down,
                "fgsea": fgsea,
                "has_gprof_up": gprof_up is not None,
                "has_gprof_down": gprof_down is not None,
                "has_fgsea": fgsea is not None,
                "up_rows": up_rows,
                "down_rows": down_rows,
                "gprof_up_rows": gprof_up_rows,
                "gprof_down_rows": gprof_down_rows,
                "fgsea_rows": fgsea_rows,
            }
        )
    body = page_hero(
        "Differential expression results.",
        "This page shows cell-type-specific differential expression outputs for the current run.",
    )
    body += """
    <section class="card">
      <div class="section-head">
        <div>
          <h2>Cell-type view</h2>
          <p>The selector remains visible even for single-cell-type runs so the review flow stays consistent across projects.</p>
        </div>
      </div>
      <div class="selector-row">
        <label for="deg-celltype" class="metric-label">Cell type</label>
        <select id="deg-celltype">
    """ + options + """
        </select>
      </div>
      <div id="deg-panel"></div>
    </section>
    """
    panel_json = json.dumps(panels)
    body += f"""
    <script>
      const degPanels = {panel_json};

      function renderGeneTable(rows) {{
        if (!rows.length) {{
          return '<p class="small">No genes are shown for this direction in the current filtered output.</p>';
        }}
        const head = '<div class="table-scroll"><table><thead><tr><th>Gene</th><th>log2FC</th><th>Adj. p</th><th>Direction</th></tr></thead><tbody>';
        const body = rows.map((row) => `
          <tr>
            <td class="mono">${{row.gene}}</td>
            <td>${{formatDisplayValue(row.log2FC, 'log2FC')}}</td>
            <td class="mono">${{formatDisplayValue(row.adjusted_p_value, 'adjusted_p_value')}}</td>
            <td>${{row.direction}}</td>
          </tr>
        `).join('');
        return head + body + '</tbody></table></div>';
      }}

      function renderEnrichmentTable(rows, kind) {{
        if (!rows.length) {{
          return '<p class="small">No enrichment rows are available for this panel.</p>';
        }}
        if (kind === 'fgsea') {{
          const head = '<div class="table-scroll"><table><thead><tr><th>Pathway</th><th>NES</th><th>Adj. p</th><th>Direction</th></tr></thead><tbody>';
          const body = rows.map((row) => `
            <tr>
              <td>${{row.term_name}}</td>
              <td>${{formatDisplayValue(row.normalized_enrichment_score, 'normalized_enrichment_score')}}</td>
              <td class="mono">${{formatDisplayValue(row.adjusted_p_value, 'adjusted_p_value')}}</td>
              <td>${{row.direction}}</td>
            </tr>
          `).join('');
          return head + body + '</tbody></table></div>';
        }}
        const head = '<div class="table-scroll"><table><thead><tr><th>Term</th><th>Source</th><th>Adj. p</th><th>Overlap</th></tr></thead><tbody>';
        const body = rows.map((row) => `
          <tr>
            <td>${{row.term_name}}</td>
            <td class="mono">${{row.source}}</td>
            <td class="mono">${{formatDisplayValue(row.adjusted_p_value, 'adjusted_p_value')}}</td>
            <td>${{formatDisplayValue(row.intersection_size, 'intersection_size')}}</td>
          </tr>
        `).join('');
        return head + body + '</tbody></table></div>';
      }}

      function renderDegPanel(cellType) {{
        const panel = degPanels.find((item) => item.cell_type === cellType) || degPanels[0];
        const volcanoBlock = panel.has_volcano ? `
            <article class="card figure">
              <img src="${{panel.volcano}}" alt="Volcano plot for ${{panel.cell_type}}" />
              <div class="figure-meta">
                <h2>Volcano plot</h2>
                <p>Real figure generated by the current pipeline run.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>Volcano plot</h2>
              <p class="small">No DEG volcano figure is available for this cell type in this run.</p>
            </article>
        `;
        const heatmapBlock = panel.has_heatmap ? `
            <article class="card figure">
              <img src="${{panel.heatmap}}" alt="Heatmap for ${{panel.cell_type}}" />
              <div class="figure-meta">
                <h2>Heatmap summary</h2>
                <p>Real figure generated by the current pipeline run.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>Heatmap summary</h2>
              <p class="small">No DEG heatmap is available for this cell type in this run.</p>
            </article>
        `;
        const gprofUpBlock = panel.has_gprof_up ? `
            <article class="card figure">
              <img src="${{panel.gprof_up}}" alt="g:Profiler enrichment for ${{panel.cell_type}} up in group 1" />
              <div class="figure-meta">
                <h2>g:Profiler: up in group 1</h2>
                <p>Top over-representation terms for filtered marker genes.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>g:Profiler: up in group 1</h2>
              <p class="small">No g:Profiler dotplot is available for this direction in this run.</p>
            </article>
        `;
        const gprofDownBlock = panel.has_gprof_down ? `
            <article class="card figure">
              <img src="${{panel.gprof_down}}" alt="g:Profiler enrichment for ${{panel.cell_type}} up in group 2" />
              <div class="figure-meta">
                <h2>g:Profiler: up in group 2</h2>
                <p>Top over-representation terms for filtered marker genes.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>g:Profiler: up in group 2</h2>
              <p class="small">No g:Profiler dotplot is available for this direction in this run.</p>
            </article>
        `;
        const fgseaBlock = panel.has_fgsea ? `
            <article class="card figure">
              <img src="${{panel.fgsea}}" alt="FGSEA plot for ${{panel.cell_type}}" />
              <div class="figure-meta">
                <h2>FGSEA summary</h2>
                <p>Top positively and negatively enriched pathways from the ranked DEG table.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>FGSEA summary</h2>
              <p class="small">No FGSEA figure is available for this cell type in this run.</p>
            </article>
        `;
        document.getElementById('deg-panel').innerHTML = `
          <div class="grid cols-3">
            <article class="card">
              <span class="metric-label">Marker genes</span>
              <span class="metric-value">${{Number(panel.marker_count).toLocaleString()}}</span>
              <span class="metric-note">Filtered table entries for ${{panel.cell_type}}</span>
            </article>
            <article class="card">
              <span class="metric-label">Group 1 cells</span>
              <span class="metric-value">${{Number(panel.group1_cells).toLocaleString()}}</span>
              <span class="metric-note">Configured comparison arm</span>
            </article>
            <article class="card">
              <span class="metric-label">Group 2 cells</span>
              <span class="metric-value">${{Number(panel.group2_cells).toLocaleString()}}</span>
              <span class="metric-note">Configured comparison arm</span>
            </article>
          </div>
          <div class="grid cols-2">
            ${{volcanoBlock}}
            ${{heatmapBlock}}
          </div>
          <div class="grid cols-2">
            <article class="card">
              <h2>Top genes up in group 1</h2>
              ${{renderGeneTable(panel.up_rows)}}
            </article>
            <article class="card">
              <h2>Top genes up in group 2</h2>
              ${{renderGeneTable(panel.down_rows)}}
            </article>
          </div>
          <div class="grid cols-2">
            ${{gprofUpBlock}}
            ${{gprofDownBlock}}
          </div>
          <div class="grid cols-2">
            <article class="card">
              <h2>Top g:Profiler terms: group 1</h2>
              ${{renderEnrichmentTable(panel.gprof_up_rows, 'gprofiler')}}
            </article>
            <article class="card">
              <h2>Top g:Profiler terms: group 2</h2>
              ${{renderEnrichmentTable(panel.gprof_down_rows, 'gprofiler')}}
            </article>
          </div>
          <div class="grid cols-2">
            ${{fgseaBlock}}
            <article class="card">
              <h2>Top FGSEA pathways</h2>
              ${{renderEnrichmentTable(panel.fgsea_rows, 'fgsea')}}
            </article>
          </div>
          <div class="card">
            <h2>Downloads</h2>
            <p><a href="{asset_link(mode, 'tables/deg/deg_filtered.tsv')}">Filtered DEG table</a> · <a href="{asset_link(mode, 'tables/deg/deg_full.tsv')}">Full DEG table</a> · <a href="{asset_link(mode, 'tables/enrichment/deg/deg_findmarkers_gprofiler.tsv')}">g:Profiler table</a> · <a href="{asset_link(mode, 'tables/enrichment/deg/deg_findmarkers_fgsea.tsv')}">FGSEA table</a></p>
          </div>
        `;
      }}

      const degSelect = document.getElementById('deg-celltype');
      degSelect.addEventListener('change', (event) => renderDegPanel(event.target.value));
      renderDegPanel(degSelect.value);
    </script>
    """
    return render_page(f"{summary['project_name']} DEG report", "deg", body, nav_disabled=data.get("nav_disabled"))


def render_pseudobulk(data: dict[str, object], mode: str) -> str:
    cell_types = [row["cell_type"] for row in data["eligibility"]]
    run_info = data["run_info"]
    group1_label = run_info.get("group1", "Group 1")
    group2_label = run_info.get("group2", "Group 2")
    count_summary = data["pb_count_summary"]
    design_summary = data["pb_design_summary"]
    pb_rows = data["pb_rows"]
    pb_fgsea_rows = data["pb_fgsea_rows"]
    pb_gprofiler_rows = data["pb_gprofiler_rows"]
    options = "".join(f'<option value="{html.escape(cell)}">{html.escape(cell)}</option>' for cell in cell_types)
    panels = []
    for cell_type in cell_types:
        panel_counts = [row for row in count_summary if row["cell_type"] == cell_type]
        panel_design = [row for row in design_summary if row["cell_type"] == cell_type]
        ranked = [row for row in pb_rows if row["cell_type"] == cell_type]
        ranked.sort(key=lambda row: abs(safe_float(row.get("log2FC"), default=0.0)), reverse=True)
        up_rows = [row for row in ranked if row.get("direction") == "up_in_group1"][:10]
        down_rows = [row for row in ranked if row.get("direction") == "up_in_group2"][:10]
        volcano = asset_link_or_none(mode, find_figure_relative_path("deg_pseudobulk", "pseudobulk_volcano", cell_type))
        heatmap = asset_link_or_none(mode, find_figure_relative_path("deg_pseudobulk", "pseudobulk_heatmap", cell_type))
        fgsea = asset_link_or_none(mode, find_figure_relative_path("deg_pseudobulk_enrichment", "deg_pseudobulk_fgsea", f"{cell_type}_nes_barplot"))
        gprof_up = asset_link_or_none(mode, find_figure_relative_path("deg_pseudobulk_enrichment", "deg_pseudobulk_gprofiler", f"{cell_type}_up_in_group1_dotplot"))
        gprof_down = asset_link_or_none(mode, find_figure_relative_path("deg_pseudobulk_enrichment", "deg_pseudobulk_gprofiler", f"{cell_type}_up_in_group2_dotplot"))
        panels.append(
            {
                "cell_type": cell_type,
                "volcano": volcano,
                "has_volcano": volcano is not None,
                "heatmap": heatmap,
                "has_heatmap": heatmap is not None,
                "fgsea": fgsea,
                "has_fgsea": fgsea is not None,
                "gprof_up": gprof_up,
                "gprof_down": gprof_down,
                "has_gprof_up": gprof_up is not None,
                "has_gprof_down": gprof_down is not None,
                "count_rows": panel_counts,
                "design_rows": panel_design,
                "up_rows": up_rows,
                "down_rows": down_rows,
                "fgsea_rows": get_top_enrichment_rows(pb_fgsea_rows, cell_type, None),
                "gprof_up_rows": get_top_enrichment_rows(pb_gprofiler_rows, cell_type, "up_in_group1"),
                "gprof_down_rows": get_top_enrichment_rows(pb_gprofiler_rows, cell_type, "up_in_group2"),
            }
        )
    body = page_hero(
        "Pseudobulk results.",
        "This page combines pseudobulk figures with sample-aware supporting tables and enrichment results.",
    )
    body += """
    <section class="card">
      <div class="selector-row">
        <label for="pb-celltype" class="metric-label">Cell type</label>
        <select id="pb-celltype">
    """ + options + """
        </select>
      </div>
      <div id="pb-panel"></div>
    </section>
    """
    panel_json = json.dumps(panels)
    body += f"""
    <script>
      const pbPanels = {panel_json};

      function simpleTable(rows, columns) {{
        if (!rows.length) {{
          return '<p class="small">No supporting rows are available for this cell type.</p>';
        }}
        const head = '<div class="table-scroll"><table><thead><tr>' + columns.map((col) => `<th>${{col.label}}</th>`).join('') + '</tr></thead><tbody>';
        const body = rows.map((row) => '<tr>' + columns.map((col) => `<td>${{formatDisplayValue(row[col.key], col.key)}}</td>`).join('') + '</tr>').join('');
        return head + body + '</tbody></table></div>';
      }}

      function renderPbPanel(cellType) {{
        const panel = pbPanels.find((item) => item.cell_type === cellType) || pbPanels[0];
        const volcanoBlock = panel.has_volcano ? `
            <article class="card figure">
              <img src="${{panel.volcano}}" alt="Pseudobulk volcano plot for ${{panel.cell_type}}" />
              <div class="figure-meta">
                <h2>Pseudobulk volcano</h2>
                <p>Real figure generated from the current project outputs.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>Pseudobulk volcano</h2>
              <p class="small">No pseudobulk volcano figure is available for this cell type. This usually means eligibility was not met or the figure was not generated.</p>
            </article>
        `;
        const heatmapBlock = panel.has_heatmap ? `
            <article class="card figure">
              <img src="${{panel.heatmap}}" alt="Pseudobulk heatmap for ${{panel.cell_type}}" />
              <div class="figure-meta">
                <h2>Pseudobulk heatmap</h2>
                <p>Heatmap summary for the most shifted pseudobulk features in the selected cell type.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>Pseudobulk heatmap</h2>
              <p class="small">No pseudobulk heatmap is available for this cell type in this run.</p>
            </article>
        `;
        const fgseaBlock = panel.has_fgsea ? `
            <article class="card figure">
              <img src="${{panel.fgsea}}" alt="Pseudobulk FGSEA plot for ${{panel.cell_type}}" />
              <div class="figure-meta">
                <h2>Pseudobulk FGSEA</h2>
                <p>Top enriched pathways from the ranked pseudobulk differential expression table.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>Pseudobulk FGSEA</h2>
              <p class="small">No pseudobulk FGSEA figure is available for this cell type in this run.</p>
            </article>
        `;
        const gprofUpBlock = panel.has_gprof_up ? `
            <article class="card figure">
              <img src="${{panel.gprof_up}}" alt="Pseudobulk g:Profiler for ${{panel.cell_type}} up in group 1" />
              <div class="figure-meta">
                <h2>g:Profiler: {html.escape(group1_label)}-higher</h2>
                <p>Over-representation results for pseudobulk genes prioritized in this direction.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>g:Profiler: {html.escape(group1_label)}-higher</h2>
              <p class="small">No g:Profiler dotplot is available for this direction in this run.</p>
            </article>
        `;
        const gprofDownBlock = panel.has_gprof_down ? `
            <article class="card figure">
              <img src="${{panel.gprof_down}}" alt="Pseudobulk g:Profiler for ${{panel.cell_type}} up in group 2" />
              <div class="figure-meta">
                <h2>g:Profiler: {html.escape(group2_label)}-higher</h2>
                <p>Over-representation results for pseudobulk genes prioritized in this direction.</p>
              </div>
            </article>
        ` : `
            <article class="card">
              <h2>g:Profiler: {html.escape(group2_label)}-higher</h2>
              <p class="small">No g:Profiler dotplot is available for this direction in this run.</p>
            </article>
        `;
        document.getElementById('pb-panel').innerHTML = `
          <div class="grid cols-2">
            ${{volcanoBlock}}
            ${{heatmapBlock}}
          </div>
          <div class="grid cols-2">
            <article class="card">
              <h2>Top genes up in {html.escape(group1_label)}</h2>
              ${{simpleTable(panel.up_rows, [
                {{ key: 'gene', label: 'Gene' }},
                {{ key: 'log2FC', label: 'log2FC' }},
                {{ key: 'adjusted_p_value', label: 'Adj. p' }},
                {{ key: 'direction', label: 'Direction' }},
              ])}}
            </article>
            <article class="card">
              <h2>Top genes up in {html.escape(group2_label)}</h2>
              ${{simpleTable(panel.down_rows, [
                {{ key: 'gene', label: 'Gene' }},
                {{ key: 'log2FC', label: 'log2FC' }},
                {{ key: 'adjusted_p_value', label: 'Adj. p' }},
                {{ key: 'direction', label: 'Direction' }},
              ])}}
            </article>
          </div>
          <div class="grid cols-2">
            ${{gprofUpBlock}}
            ${{gprofDownBlock}}
          </div>
          <div class="grid cols-2">
            <article class="card">
              <h2>Top g:Profiler terms: {html.escape(group1_label)}</h2>
              ${{simpleTable(panel.gprof_up_rows, [
                {{ key: 'term_name', label: 'Term' }},
                {{ key: 'source', label: 'Source' }},
                {{ key: 'adjusted_p_value', label: 'Adj. p' }},
                {{ key: 'intersection_size', label: 'Overlap' }},
              ])}}
            </article>
            <article class="card">
              <h2>Top g:Profiler terms: {html.escape(group2_label)}</h2>
              ${{simpleTable(panel.gprof_down_rows, [
                {{ key: 'term_name', label: 'Term' }},
                {{ key: 'source', label: 'Source' }},
                {{ key: 'adjusted_p_value', label: 'Adj. p' }},
                {{ key: 'intersection_size', label: 'Overlap' }},
              ])}}
            </article>
          </div>
          <div class="grid cols-2">
            ${{fgseaBlock}}
            <article class="card">
              <h2>Top FGSEA pathways</h2>
              ${{simpleTable(panel.fgsea_rows, [
                {{ key: 'term_name', label: 'Pathway' }},
                {{ key: 'normalized_enrichment_score', label: 'NES' }},
                {{ key: 'adjusted_p_value', label: 'Adj. p' }},
                {{ key: 'direction', label: 'Direction' }},
              ])}}
            </article>
          </div>
          <div class="grid cols-2">
            <article class="card">
              <h2>Per-sample count summary</h2>
              ${{simpleTable(panel.count_rows, [
                {{ key: 'sample_id', label: 'Sample' }},
                {{ key: 'group', label: 'Group' }},
                {{ key: 'n_cells', label: 'Cells' }},
              ])}}
            </article>
            <article class="card">
              <h2>Design summary</h2>
              ${{simpleTable(panel.design_rows, [
                {{ key: 'sample_id', label: 'Sample' }},
                {{ key: 'group', label: 'Group' }},
                {{ key: 'cell_type', label: 'Cell type' }},
              ])}}
            </article>
          </div>
          <div class="card">
            <h2>Downloads</h2>
            <p><a href="{asset_link(mode, 'tables/pseudobulk/pseudobulk_full.tsv')}">Full pseudobulk table</a> · <a href="{asset_link(mode, 'tables/pseudobulk/pseudobulk_count_summary.tsv')}">Count summary</a> · <a href="{asset_link(mode, 'tables/pseudobulk/pseudobulk_design_summary.tsv')}">Design summary</a> · <a href="{asset_link(mode, 'tables/enrichment/deg/deg_pseudobulk_gprofiler.tsv')}">g:Profiler table</a> · <a href="{asset_link(mode, 'tables/enrichment/deg/deg_pseudobulk_fgsea.tsv')}">FGSEA table</a></p>
          </div>
        `;
      }}

      const pbSelect = document.getElementById('pb-celltype');
      pbSelect.addEventListener('change', (event) => renderPbPanel(event.target.value));
      renderPbPanel(pbSelect.value);
    </script>
    """
    return render_page("Demo project copy pseudobulk", "pseudobulk", body, nav_disabled=data.get("nav_disabled"))


def render_scenic(data: dict[str, object], mode: str) -> str:
    scenic_import_summary = data["scenic_import_summary"]
    scenic_regulon_summary = data["scenic_regulon_summary"]
    scenic_aucell_summary = data["scenic_aucell_summary"]
    scenic_adjacency_summary = data["scenic_adjacency_summary"]
    scenic_diff_filtered = data["scenic_diff_filtered"]
    scenic_diff_full = data["scenic_diff_full"]
    scenic_target_gene_sets = data["scenic_target_gene_sets"]
    scenic_enrichment_summary = data["scenic_enrichment_summary"]
    scenic_enrichment_skips = data["scenic_enrichment_skips"]
    scenic_gprofiler_rows = data["scenic_gprofiler_rows"]
    has_real_scenic = len(scenic_import_summary) > 0 and (
        len(scenic_regulon_summary) > 0
        or len(scenic_aucell_summary) > 0
        or len(scenic_adjacency_summary) > 0
        or len(scenic_diff_filtered) > 0
        or len(scenic_target_gene_sets) > 0
    )

    if has_real_scenic:
        cell_types = [row["cell_type"] for row in scenic_import_summary if row.get("status") == "ready"] or [row["cell_type"] for row in scenic_import_summary]
        regulon_by_cell = {cell: [row for row in scenic_regulon_summary if row["cell_type"] == cell] for cell in cell_types}
        aucell_by_cell = {cell: [row for row in scenic_aucell_summary if row["cell_type"] == cell] for cell in cell_types}
        adjacency_by_cell = {cell: [row for row in scenic_adjacency_summary if row["cell_type"] == cell] for cell in cell_types}
        diff_filtered_by_cell = {cell: [row for row in scenic_diff_filtered if row.get("cell_type") == cell] for cell in cell_types}
        diff_full_by_cell = {cell: [row for row in scenic_diff_full if row.get("cell_type") == cell] for cell in cell_types}
        target_gene_sets_by_cell = {cell: [row for row in scenic_target_gene_sets if row.get("cell_type") == cell] for cell in cell_types}
        enrichment_by_cell = {cell: [row for row in scenic_enrichment_summary if row.get("cell_type") == cell] for cell in cell_types}
        enrichment_skips_by_cell = {cell: [row for row in scenic_enrichment_skips if row.get("cell_type") == cell] for cell in cell_types}
        gprofiler_by_cell = {cell: [row for row in scenic_gprofiler_rows if row.get("cell_type") == cell] for cell in cell_types}
        panels = []
        for cell_type in cell_types:
            import_row = next((row for row in scenic_import_summary if row.get("cell_type") == cell_type), {})
            regulon_rows = list(regulon_by_cell.get(cell_type, []))
            regulon_rows.sort(key=lambda row: safe_float(row.get("mean_auc"), default=0.0), reverse=True)
            aucell_rows = list(aucell_by_cell.get(cell_type, []))
            aucell_rows.sort(key=lambda row: (str(row.get("group", "")), -safe_float(row.get("mean_auc"), default=0.0)))
            adjacency_rows = list(adjacency_by_cell.get(cell_type, []))
            adjacency_rows.sort(key=lambda row: safe_float(row.get("n_targets"), default=0.0), reverse=True)
            diff_rows = list(diff_filtered_by_cell.get(cell_type, []))
            diff_rows.sort(key=lambda row: abs(safe_float(row.get("delta_auc"), default=0.0)), reverse=True)
            target_gene_rows = list(target_gene_sets_by_cell.get(cell_type, []))
            target_gene_rows.sort(key=lambda row: safe_float(row.get("n_target_genes"), default=0.0), reverse=True)
            enrichment_rows = list(enrichment_by_cell.get(cell_type, []))
            enrichment_rows.sort(key=lambda row: (row.get("direction", ""), -safe_float(row.get("n_result_terms"), default=0.0)))
            enrichment_skip_rows = list(enrichment_skips_by_cell.get(cell_type, []))
            enrichment_skip_rows.sort(key=lambda row: (row.get("direction", ""), row.get("reason", "")))
            gprofiler_rows = list(gprofiler_by_cell.get(cell_type, []))
            gprofiler_rows.sort(
                key=lambda row: (
                    safe_float(row.get("adjusted_p_value"), default=1.0),
                    -safe_float(row.get("intersection_size"), default=0.0),
                )
            )
            group_labels = []
            for row in diff_rows:
                for key in ("group1", "group2"):
                    value = row.get(key, "")
                    if value and value not in group_labels:
                        group_labels.append(value)

            top_regulons = asset_link_or_none(
                mode, find_figure_relative_path_multi(["scenic"], "scenic_top_regulons", cell_type)
            )
            heatmap = asset_link_or_none(
                mode, find_figure_relative_path_multi(["scenic"], "scenic_regulon_activity_heatmap", cell_type)
            )
            top_regulators = asset_link_or_none(
                mode, find_figure_relative_path_multi(["scenic"], "scenic_top_regulators", cell_type)
            )
            delta_barplot = asset_link_or_none(
                mode, find_figure_relative_path_multi(["scenic"], "scenic_regulon_delta_barplot", cell_type)
            )
            volcano = asset_link_or_none(
                mode, find_figure_relative_path_multi(["scenic"], "scenic_regulon_volcano", cell_type)
            )
            enrichment_group1 = asset_link_or_none(
                mode,
                find_directional_figure_relative_path_multi(
                    ["scenic_enrichment"], "scenic_gprofiler", cell_type, "up_in_group1"
                ),
            )
            enrichment_group2 = asset_link_or_none(
                mode,
                find_directional_figure_relative_path_multi(
                    ["scenic_enrichment"], "scenic_gprofiler", cell_type, "up_in_group2"
                ),
            )
            regulon_summary_download = asset_link_or_none(
                mode,
                first_existing_relative_path(
                    [
                        TARGET_DIR / "tables" / "scenic" / f"scenic_regulon_summary_{cell_type}.tsv",
                        BUNDLE_DIR / "assets" / "tables" / "scenic" / f"scenic_regulon_summary_{cell_type}.tsv",
                    ]
                ),
            )
            aucell_download = asset_link_or_none(
                mode,
                first_existing_relative_path(
                    [
                        TARGET_DIR / "tables" / "scenic" / f"scenic_aucell_group_summary_{cell_type}.tsv",
                        BUNDLE_DIR / "assets" / "tables" / "scenic" / f"scenic_aucell_group_summary_{cell_type}.tsv",
                    ]
                ),
            )
            adjacency_download = asset_link_or_none(
                mode,
                first_existing_relative_path(
                    [
                        TARGET_DIR / "tables" / "scenic" / f"scenic_adjacency_summary_{cell_type}.tsv",
                        BUNDLE_DIR / "assets" / "tables" / "scenic" / f"scenic_adjacency_summary_{cell_type}.tsv",
                    ]
                ),
            )
            diff_filtered_download = asset_link_or_none(
                mode,
                first_existing_relative_path(
                    [
                        TARGET_DIR / "tables" / "scenic" / f"scenic_regulon_differential_filtered_{cell_type}.tsv",
                        BUNDLE_DIR / "assets" / "tables" / "scenic" / f"scenic_regulon_differential_filtered_{cell_type}.tsv",
                    ]
                ),
            )
            diff_full_download = asset_link_or_none(
                mode,
                first_existing_relative_path(
                    [
                        TARGET_DIR / "tables" / "scenic" / f"scenic_regulon_differential_full_{cell_type}.tsv",
                        BUNDLE_DIR / "assets" / "tables" / "scenic" / f"scenic_regulon_differential_full_{cell_type}.tsv",
                    ]
                ),
            )
            target_genes_download = asset_link_or_none(
                mode,
                first_existing_relative_path(
                    [
                        TARGET_DIR / "tables" / "scenic" / f"scenic_target_gene_sets_{cell_type}.tsv",
                        BUNDLE_DIR / "assets" / "tables" / "scenic" / f"scenic_target_gene_sets_{cell_type}.tsv",
                    ]
                ),
            )
            panels.append(
                {
                    "cell_type": cell_type,
                    "n_regulons": import_row.get("n_regulons", str(len(regulon_rows))),
                    "n_regulators": import_row.get("n_regulators", str(len(adjacency_rows))),
                    "n_groups": str(len({row.get("group", "") for row in aucell_rows if row.get("group", "") != ""})),
                    "regulon_rows": regulon_rows[:12],
                    "aucell_rows": aucell_rows[:12],
                    "adjacency_rows": adjacency_rows[:12],
                    "diff_rows": diff_rows[:12],
                    "target_gene_rows": target_gene_rows[:12],
                    "enrichment_rows": enrichment_rows[:12],
                    "enrichment_skip_rows": enrichment_skip_rows[:12],
                    "gprofiler_rows": gprofiler_rows[:12],
                    "diff_total_rows": len(diff_full_by_cell.get(cell_type, [])) or len(diff_rows),
                    "group1_label": group_labels[0] if len(group_labels) > 0 else data["run_info"].get("group1", "Group 1"),
                    "group2_label": group_labels[1] if len(group_labels) > 1 else data["run_info"].get("group2", "Group 2"),
                    "top_regulons": top_regulons,
                    "heatmap": heatmap,
                    "top_regulators": top_regulators,
                    "delta_barplot": delta_barplot,
                    "volcano": volcano,
                    "enrichment_group1": enrichment_group1,
                    "enrichment_group2": enrichment_group2,
                    "has_top_regulons": top_regulons is not None,
                    "has_heatmap": heatmap is not None,
                    "has_top_regulators": top_regulators is not None,
                    "has_delta_barplot": delta_barplot is not None,
                    "has_volcano": volcano is not None,
                    "has_enrichment_group1": enrichment_group1 is not None,
                    "has_enrichment_group2": enrichment_group2 is not None,
                    "regulon_summary_download": regulon_summary_download,
                    "aucell_download": aucell_download,
                    "adjacency_download": adjacency_download,
                    "diff_filtered_download": diff_filtered_download,
                    "diff_full_download": diff_full_download,
                    "target_genes_download": target_genes_download,
                }
            )

        options = "".join(f'<option value="{html.escape(cell)}">{html.escape(cell)}</option>' for cell in cell_types)
        panel_json = json.dumps(panels)
        body = page_hero(
            "SCENIC results.",
            "This page summarizes regulon strength, between-group shifts, and regulator connectivity for each selected cell type.",
            "SCENIC cards are populated from imported summary tables and matched figure outputs for the current run.",
        )
        body += """
        <section class="card">
          <div class="selector-row">
            <label for="scenic-celltype" class="metric-label">Cell type</label>
            <select id="scenic-celltype">
        """ + options + """
            </select>
          </div>
          <div id="scenic-panel"></div>
        </section>
        """
        body += f"""
        <script>
          const scenicPanels = {panel_json};

          function renderScenicTable(rows, columns) {{
            if (!rows.length) {{
              return '<p class="small">No rows available for this panel.</p>';
            }}
            const head = '<div class="table-scroll"><table><thead><tr>' + columns.map((col) => `<th>${{col.label}}</th>`).join('') + '</tr></thead><tbody>';
            const body = rows.map((row) => '<tr>' + columns.map((col) => `<td>${{formatDisplayValue(row[col.key], col.key)}}</td>`).join('') + '</tr>').join('');
            return head + body + '</tbody></table></div>';
          }}

          function renderScenicPanel(cellType) {{
            const panel = scenicPanels.find((item) => item.cell_type === cellType) || scenicPanels[0];
            const regulonFigureBlock = panel.has_top_regulons ? `
                <article class="card figure">
                  <img src="${{panel.top_regulons}}" alt="Top SCENIC regulons for ${{panel.cell_type}}" />
                  <div class="figure-meta">
                    <h2>Top regulons</h2>
                    <p>Highest-scoring regulons ranked within the selected cell type.</p>
                  </div>
                </article>
            ` : `
                <article class="card">
                  <h2>Top regulons</h2>
                  <p class="small">No top regulon figure is available for this cell type in this run.</p>
                </article>
            `;
            const heatmapBlock = panel.has_heatmap ? `
                <article class="card figure">
                  <img src="${{panel.heatmap}}" alt="SCENIC regulon activity heatmap for ${{panel.cell_type}}" />
                  <div class="figure-meta">
                    <h2>Regulon activity by group</h2>
                    <p>AUCell-based heatmap summarizing group-level regulon activity patterns.</p>
                  </div>
                </article>
            ` : `
                <article class="card">
                  <h2>Regulon activity by group</h2>
                  <p class="small">No regulon activity heatmap is available for this cell type in this run.</p>
                </article>
            `;
            const regulatorBlock = panel.has_top_regulators ? `
                <article class="card figure">
                  <img src="${{panel.top_regulators}}" alt="Top SCENIC regulators for ${{panel.cell_type}}" />
                  <div class="figure-meta">
                    <h2>Top regulators</h2>
                    <p>Connectivity summary ranked by target count within the inferred network.</p>
                  </div>
                </article>
            ` : `
                <article class="card">
                  <h2>Top regulators</h2>
                  <p class="small">No top regulator figure is available for this cell type in this run.</p>
                </article>
            `;
            const deltaBlock = panel.has_delta_barplot ? `
                <article class="card figure">
                  <img src="${{panel.delta_barplot}}" alt="SCENIC regulon delta summary for ${{panel.cell_type}}" />
                  <div class="figure-meta">
                    <h2>Differential regulon shifts</h2>
                    <p>Per-regulon activity deltas between the two detected groups for this cell type.</p>
                  </div>
                </article>
            ` : `
                <article class="card">
                  <h2>Differential regulon shifts</h2>
                  <p class="small">No regulon delta barplot is available for this cell type in this run.</p>
                </article>
            `;
            const volcanoBlock = panel.has_volcano ? `
                <article class="card figure">
                  <img src="${{panel.volcano}}" alt="SCENIC regulon differential volcano for ${{panel.cell_type}}" />
                  <div class="figure-meta">
                    <h2>Differential regulon volcano</h2>
                    <p>Significance and effect-size summary for regulon activity differences.</p>
                  </div>
                </article>
            ` : `
                <article class="card">
                  <h2>Differential regulon volcano</h2>
                  <p class="small">No differential regulon volcano figure is available for this cell type in this run.</p>
                </article>
            `;
            const enrichmentGroup1Block = panel.has_enrichment_group1 ? `
                <article class="card figure">
                  <img src="${{panel.enrichment_group1}}" alt="SCENIC enrichment for ${{panel.cell_type}} up in group 1" />
                  <div class="figure-meta">
                    <h2>${{panel.group1_label}}-higher regulons</h2>
                    <p>g:Profiler enrichment for regulon target programs prioritized in this direction.</p>
                  </div>
                </article>
            ` : `
                <article class="card">
                  <h2>${{panel.group1_label}}-higher regulons</h2>
                  <p class="small">No enrichment dotplot is available for this cell type in this direction.</p>
                </article>
            `;
            const enrichmentGroup2Block = panel.has_enrichment_group2 ? `
                <article class="card figure">
                  <img src="${{panel.enrichment_group2}}" alt="SCENIC enrichment for ${{panel.cell_type}} up in group 2" />
                  <div class="figure-meta">
                    <h2>${{panel.group2_label}}-higher regulons</h2>
                    <p>g:Profiler enrichment for regulon target programs prioritized in this direction.</p>
                  </div>
                </article>
            ` : `
                <article class="card">
                  <h2>${{panel.group2_label}}-higher regulons</h2>
                  <p class="small">No enrichment dotplot is available for this cell type in this direction.</p>
                </article>
            `;
            const skippedEnrichmentBlock = panel.enrichment_skip_rows.length ? `
                <article class="card">
                  <h2>Skipped enrichment calls</h2>
                  ${{renderScenicTable(panel.enrichment_skip_rows, [
                    {{ key: 'direction', label: 'Direction' }},
                    {{ key: 'method', label: 'Method' }},
                    {{ key: 'reason', label: 'Reason' }},
                  ])}}
                </article>
            ` : '';
            const enrichmentSummaryClass = panel.enrichment_skip_rows.length ? 'card' : 'card card-span-2';
            document.getElementById('scenic-panel').innerHTML = `
              <div class="grid cols-3">
                <article class="card">
                  <span class="metric-label">Regulons</span>
                  <span class="metric-value">${{Number(panel.n_regulons || 0).toLocaleString()}}</span>
                  <span class="metric-note">Imported for ${{panel.cell_type}}</span>
                </article>
                <article class="card">
                  <span class="metric-label">Regulators</span>
                  <span class="metric-value">${{Number(panel.n_regulators || 0).toLocaleString()}}</span>
                  <span class="metric-note">Distinct regulators in adjacency summary</span>
                </article>
                <article class="card">
                  <span class="metric-label">Groups summarized</span>
                  <span class="metric-value">${{Number(panel.n_groups || 0).toLocaleString()}}</span>
                  <span class="metric-note">Observed in AUCell group summary</span>
                </article>
              </div>
              <section class="section-divider">
                <h2>Landscape</h2>
                <p>Start with the overall regulon landscape for the selected cell type before moving into between-group contrasts.</p>
              </section>
              <div class="grid cols-3">
                ${{regulonFigureBlock}}
                ${{heatmapBlock}}
                ${{regulatorBlock}}
              </div>
              <div class="grid cols-2">
                <article class="card">
                  <h2>Top regulon summary</h2>
                  ${{renderScenicTable(panel.regulon_rows, [
                    {{ key: 'regulon', label: 'Regulon' }},
                    {{ key: 'n_targets', label: 'Targets' }},
                    {{ key: 'mean_auc', label: 'Mean AUC' }},
                  ])}}
                </article>
                <article class="card">
                  <h2>AUCell group summary</h2>
                  ${{renderScenicTable(panel.aucell_rows, [
                    {{ key: 'group', label: 'Group' }},
                    {{ key: 'regulon', label: 'Regulon' }},
                    {{ key: 'mean_auc', label: 'Mean AUC' }},
                  ])}}
                </article>
              </div>
              <article class="card">
                <h2>Adjacency summary</h2>
                ${{renderScenicTable(panel.adjacency_rows, [
                  {{ key: 'regulator', label: 'Regulator' }},
                  {{ key: 'n_targets', label: 'Targets' }},
                  {{ key: 'mean_importance', label: 'Mean importance' }},
                ])}}
              </article>
              <section class="section-divider">
                <h2>Differential activity</h2>
                <p>Then inspect which regulons shift between the two groups and how large those changes are.</p>
              </section>
              <div class="grid cols-2">
                ${{deltaBlock}}
                ${{volcanoBlock}}
              </div>
              <div class="grid cols-2">
                <article class="card">
                  <h2>Differential regulon table</h2>
                  <p class="table-caption">Showing the top ${{panel.diff_rows.length}} regulons ranked by absolute activity shift. Full differential rows for this cell type: ${{Number(panel.diff_total_rows || 0).toLocaleString()}}.</p>
                  ${{renderScenicTable(panel.diff_rows, [
                    {{ key: 'tf', label: 'TF' }},
                    {{ key: 'delta_auc', label: 'Delta AUC' }},
                    {{ key: 'adjusted_p_value', label: 'Adj. p' }},
                    {{ key: 'direction', label: 'Direction' }},
                  ])}}
                </article>
                <article class="card">
                  <h2>Target gene set summary</h2>
                  ${{renderScenicTable(panel.target_gene_rows, [
                    {{ key: 'direction', label: 'Direction' }},
                    {{ key: 'n_regulons', label: 'Regulons' }},
                    {{ key: 'n_target_genes', label: 'Target genes' }},
                    {{ key: 'group1', label: 'Group 1' }},
                    {{ key: 'group2', label: 'Group 2' }},
                  ])}}
                </article>
              </div>
              <section class="section-divider">
                <h2>Enrichment</h2>
                <p>Finally move from shifted regulons into the pathway-level interpretation and any skipped enrichment calls.</p>
              </section>
              <div class="grid cols-2">
                ${{enrichmentGroup1Block}}
                ${{enrichmentGroup2Block}}
              </div>
              <div class="grid cols-2">
                <article class="${{enrichmentSummaryClass}}">
                  <h2>Enrichment run summary</h2>
                  ${{renderScenicTable(panel.enrichment_rows, [
                    {{ key: 'direction', label: 'Direction' }},
                    {{ key: 'n_input_genes', label: 'Input genes' }},
                    {{ key: 'n_result_terms', label: 'Result terms' }},
                    {{ key: 'status', label: 'Status' }},
                  ])}}
                </article>
                ${{skippedEnrichmentBlock}}
              </div>
              <article class="card">
                <h2>Top enrichment terms</h2>
                ${{renderScenicTable(panel.gprofiler_rows, [
                  {{ key: 'direction', label: 'Direction' }},
                  {{ key: 'source', label: 'Source' }},
                  {{ key: 'term_name', label: 'Term' }},
                  {{ key: 'adjusted_p_value', label: 'Adj. p' }},
                  {{ key: 'intersection_size', label: 'Hits' }},
                ])}}
              </article>
              <div class="card">
                <h2>Downloads</h2>
                <p><a href="{asset_link(mode, 'tables/scenic/scenic_regulon_summary_combined.tsv')}">Combined regulon summary</a> · <a href="{asset_link(mode, 'tables/scenic/scenic_aucell_group_summary.tsv')}">AUCell group summary</a> · <a href="{asset_link(mode, 'tables/scenic/scenic_adjacency_summary.tsv')}">Adjacency summary</a> · <a href="{asset_link(mode, 'tables/scenic/scenic_import_manifest.tsv')}">Import manifest</a> · <a href="{asset_link(mode, 'report_bundle/assets/tables/scenic/scenic_regulon_differential_filtered.tsv')}">Differential regulon table</a> · <a href="{asset_link(mode, 'report_bundle/assets/tables/scenic/scenic_regulon_differential_full.tsv')}">Full differential table</a> · <a href="{asset_link(mode, 'report_bundle/assets/tables/scenic/scenic_target_gene_sets.tsv')}">Target gene sets</a> · <a href="{asset_link(mode, 'report_bundle/assets/tables/enrichment/scenic/scenic_gprofiler.tsv')}">Enrichment table</a> · <a href="{asset_link(mode, 'report_bundle/assets/metadata/scenic_enrichment_run_summary.tsv')}">Enrichment summary</a> · <a href="{asset_link(mode, 'report_bundle/assets/metadata/scenic_enrichment_skips.tsv')}">Enrichment skips</a></p>
                <p class="small" style="margin-top:12px;">Selected cell type downloads: ${{[
                  panel.regulon_summary_download ? `<a href="${{panel.regulon_summary_download}}">Regulon summary</a>` : null,
                  panel.aucell_download ? `<a href="${{panel.aucell_download}}">AUCell summary</a>` : null,
                  panel.adjacency_download ? `<a href="${{panel.adjacency_download}}">Adjacency summary</a>` : null,
                  panel.diff_filtered_download ? `<a href="${{panel.diff_filtered_download}}">Filtered diff</a>` : null,
                  panel.diff_full_download ? `<a href="${{panel.diff_full_download}}">Full diff</a>` : null,
                  panel.target_genes_download ? `<a href="${{panel.target_genes_download}}">Target gene sets</a>` : null,
                ].filter(Boolean).join(' · ') || 'No cell-type-specific downloads detected.'}}</p>
              </div>
            `;
          }}

          const scenicSelect = document.getElementById('scenic-celltype');
          scenicSelect.addEventListener('change', (event) => renderScenicPanel(event.target.value));
          renderScenicPanel(scenicSelect.value);
        </script>
        """
        return render_page("SCENIC results", "scenic", body, nav_disabled=data.get("nav_disabled"))

    cell_types = [row["cell_type"] for row in data["eligibility"]]
    scenic_rows = data["mock_scenic"]
    rows_by_cell = {cell: [row for row in scenic_rows if row["cell_type"] == cell] for cell in cell_types}
    bars = {}
    for cell_type, rows in rows_by_cell.items():
        max_auc = max(float(row["mean_auc"]) for row in rows) if rows else 1.0
        bar_html = "".join(
            f"""
            <div class="bar-row">
              <strong>{html.escape(row['regulon'])}</strong>
              <div class="track"><div class="fill" style="width: {math.floor(float(row['mean_auc']) / max_auc * 100)}%"></div></div>
              <span>{fmt_float(row['mean_auc'])}</span>
            </div>
            """
            for row in rows
        )
        bars[cell_type] = bar_html
    options = "".join(f'<option value="{html.escape(cell)}">{html.escape(cell)}</option>' for cell in cell_types)
    bars_json = json.dumps(bars)
    tables_json = json.dumps(rows_by_cell)
    if data["has_mock_preview"]:
        subtitle = "This preview page is used to validate SCENIC layout before finalized report outputs are available."
        note = "Synthetic preview only. Content on this page is generated for layout testing and should not be interpreted biologically."
    else:
        subtitle = "This page reserves the SCENIC report structure until finalized outputs are available."
        note = "No SCENIC preview was generated for this run. Connect this page to finalized SCENIC outputs when they become available."
    scenic_source_note = (
        f'Source file: <a href="{asset_link(mode, "tables/scenic/mock_regulon_summary.tsv")}">tables/scenic/mock_regulon_summary.tsv</a>'
        if data["has_mock_preview"]
        else "No SCENIC preview table was generated for this run."
    )
    body = page_hero("SCENIC preview.", subtitle, note)
    body += """
    <section class="card">
      <div class="selector-row">
        <label for="scenic-celltype" class="metric-label">Cell type</label>
        <select id="scenic-celltype">
    """ + options + """
        </select>
      </div>
      <div id="scenic-panel"></div>
    </section>
    """
    body += f"""
    <script>
      const scenicBars = {bars_json};
      const scenicTables = {tables_json};

      function renderScenicPanel(cellType) {{
        const rows = scenicTables[cellType] || [];
        const tableRows = rows.map((row) => `
          <tr>
            <td class="mono">${{row.regulon}}</td>
            <td>${{row.mean_auc}}</td>
            <td>${{row.target_genes}}</td>
            <td>${{row.evidence}}</td>
          </tr>
        `).join('');
        document.getElementById('scenic-panel').innerHTML = `
          <div class="grid cols-2">
            <article class="card">
              <h2>Preview regulon ranking</h2>
              <div class="bars">${{scenicBars[cellType] || ''}}</div>
            </article>
            <article class="card">
              <h2>Planned figure panel</h2>
              <p class="small">This reserved panel can later host regulon activity figures, target enrichment summaries, or network snapshots.</p>
            </article>
          </div>
          <div class="card">
            <h2>Preview table</h2>
            <table>
              <thead><tr><th>Regulon</th><th>Mean AUC</th><th>Target genes</th><th>Evidence</th></tr></thead>
              <tbody>${{tableRows}}</tbody>
            </table>
            <p class="small">{scenic_source_note}</p>
          </div>
        `;
      }}

      const scenicSelect = document.getElementById('scenic-celltype');
      scenicSelect.addEventListener('change', (event) => renderScenicPanel(event.target.value));
      renderScenicPanel(scenicSelect.value);
    </script>
    """
    return render_page("Demo project copy SCENIC preview", "scenic", body, nav_disabled=data.get("nav_disabled"))


def render_liana(data: dict[str, object], mode: str) -> str:
    liana_groups = data["liana_groups"]
    liana_summary = data["liana_summary"]
    liana_aggregate_tables = data["liana_aggregate_tables"]
    liana_raw_tables = data["liana_raw_tables"]
    liana_figure_assets = data["liana_figure_assets"]
    has_real_liana = len(liana_groups) > 0

    if has_real_liana:
        subtitle = "This page shows group-specific LIANA summary figures, ranked interaction tables, and a compact raw interaction preview."
        note = "When LIANA figures are available, they are matched to groups automatically from the generated run outputs."
    elif data["has_mock_preview"]:
        subtitle = "This preview uses synthetic LIANA content to validate navigation and panel structure."
        note = "Synthetic preview only. These interaction scores are not pipeline outputs."
    else:
        subtitle = "This page reserves the LIANA report structure until run outputs are available."
        note = "No LIANA tables or preview assets were available for this run."

    body = page_hero("LIANA results.", subtitle, note)
    body += render_liana_subnav("group")

    if not has_real_liana and data["has_mock_preview"]:
        cell_types = [row["cell_type"] for row in data["eligibility"]]
        liana_rows = data["mock_liana"]
        rows_by_sender = {cell: [row for row in liana_rows if row["sender"] == cell or row["receiver"] == cell] for cell in cell_types}
        options = "".join(f'<option value="{html.escape(cell)}">{html.escape(cell)}</option>' for cell in cell_types)
        rows_json = json.dumps(rows_by_sender)
        liana_source_note = f'<a href="{asset_link(mode, "tables/liana/mock_interactions.tsv")}">tables/liana/mock_interactions.tsv</a>'
        body += """
        <section class="card">
          <div class="selector-row">
            <label for="liana-celltype" class="metric-label">Cell type focus</label>
            <select id="liana-celltype">
        """ + options + """
            </select>
          </div>
          <div id="liana-panel"></div>
        </section>
        """
        body += f"""
        <script>
          const lianaRows = {rows_json};

          function renderLianaPanel(cellType) {{
            const rows = lianaRows[cellType] || [];
            const htmlRows = rows.map((row) => `
              <tr>
                <td>${{row.sender}}</td>
                <td>${{row.receiver}}</td>
                <td class="mono">${{row.ligand_receptor}}</td>
                <td>${{row.consensus_score}}</td>
                <td>${{row.evidence}}</td>
              </tr>
            `).join('');
            document.getElementById('liana-panel').innerHTML = `
              <div class="grid cols-2">
                <article class="card">
                  <h2>Priority interactions</h2>
                  <table>
                    <thead><tr><th>Sender</th><th>Receiver</th><th>Ligand-receptor</th><th>Score</th><th>Evidence</th></tr></thead>
                    <tbody>${{htmlRows}}</tbody>
                  </table>
                </article>
                <article class="card">
                  <h2>Planned figure panel</h2>
                  <p class="small">This panel is reserved for future sender-receiver summaries and enrichment figures.</p>
                </article>
              </div>
              <div class="card">
                <h2>Preview source</h2>
                <p>{liana_source_note}</p>
              </div>
            `;
          }}

          const lianaSelect = document.getElementById('liana-celltype');
          lianaSelect.addEventListener('change', (event) => renderLianaPanel(event.target.value));
          renderLianaPanel(lianaSelect.value);
        </script>
        """
        return render_page("Demo project copy LIANA preview", "liana", body, nav_disabled=data.get("nav_disabled"))

    if not has_real_liana:
        body += """
        <section class="card">
          <h2>LIANA status</h2>
          <p class="small">No LIANA outputs were detected for this run.</p>
        </section>
        """
        return render_page("LIANA results", "liana", body, nav_disabled=data.get("nav_disabled"))

    group_options = "".join(f'<option value="{html.escape(group)}">{html.escape(group)}</option>' for group in liana_groups)
    liana_payload = []
    for group in liana_groups:
        summary_row = next((row for row in liana_summary if row.get("group") == group), {})
        aggregate_rows = get_top_liana_aggregate_rows(liana_aggregate_tables.get(group, []))
        raw_rows = get_top_liana_raw_rows(liana_raw_tables.get(group, []))
        group_figure_assets = liana_figure_assets.get("by_group", {}).get(group, {})
        liana_payload.append(
            {
                "group": group,
                "n_interactions": summary_row.get("n_interactions", ""),
                "n_source_cells": summary_row.get("n_source_cells", ""),
                "n_target_cells": summary_row.get("n_target_cells", ""),
                "aggregate_total_rows": len(liana_aggregate_tables.get(group, [])),
                "raw_total_rows": len(liana_raw_tables.get(group, [])),
                "aggregate_rows": aggregate_rows,
                "raw_rows": raw_rows,
                "aggregate_link": asset_link(mode, f"tables/liana/liana_{group}_aggregate.tsv"),
                "raw_link": asset_link(mode, f"tables/liana/liana_{group}_raw.tsv"),
                "heatmap_link": asset_link_or_none(mode, group_figure_assets.get("heatmap")),
                "circos_link": asset_link_or_none(mode, group_figure_assets.get("circos")),
                "top_pairs_link": asset_link_or_none(mode, group_figure_assets.get("top_pairs")),
            }
        )
    payload_json = json.dumps(liana_payload)
    body += """
    <section class="card">
      <div class="selector-row">
        <label for="liana-group" class="metric-label">Group</label>
        <select id="liana-group">
    """ + group_options + """
        </select>
      </div>
      <div id="liana-panel"></div>
    </section>
    """
    body += f"""
    <script>
      const lianaGroups = {payload_json};

      function renderTable(rows, columns) {{
        if (!rows.length) {{
          return '<p class="small">No rows available for this panel.</p>';
        }}
        const head = '<div class="table-scroll"><table><thead><tr>' + columns.map((col) => `<th>${{col.label}}</th>`).join('') + '</tr></thead><tbody>';
        const body = rows.map((row) => '<tr>' + columns.map((col) => `<td>${{formatDisplayValue(row[col.key], col.key)}}</td>`).join('') + '</tr>').join('');
        return head + body + '</tbody></table></div>';
      }}

      function renderLianaPanel(group) {{
        const panel = lianaGroups.find((item) => item.group === group) || lianaGroups[0];
        const hasAnyFigures = Boolean(panel.heatmap_link || panel.circos_link || panel.top_pairs_link);
        document.getElementById('liana-panel').innerHTML = `
          <div class="grid cols-3">
            <article class="card">
              <span class="metric-label">Aggregate interactions</span>
              <span class="metric-value">${{Number(panel.n_interactions || 0).toLocaleString()}}</span>
              <span class="metric-note">Reported for ${{panel.group}}</span>
            </article>
            <article class="card">
              <span class="metric-label">Sender cell types</span>
              <span class="metric-value">${{Number(panel.n_source_cells || 0).toLocaleString()}}</span>
              <span class="metric-note">Distinct sender populations</span>
            </article>
            <article class="card">
              <span class="metric-label">Receiver cell types</span>
              <span class="metric-value">${{Number(panel.n_target_cells || 0).toLocaleString()}}</span>
              <span class="metric-note">Distinct receiver populations</span>
            </article>
          </div>
          ${{
            hasAnyFigures ? `
              <div class="grid cols-2">
                <article class="card">
                  <h2>Global heatmap</h2>
                  <p class="table-caption">Interaction intensity summary for the selected group.</p>
                  ${{panel.heatmap_link ? `<div class="plot-frame"><img src="${{panel.heatmap_link}}" alt="LIANA heatmap for ${{panel.group}}" /></div>` : '<p class="small">No LIANA heatmap is available for this group.</p>'}}
                </article>
                <article class="card">
                  <h2>Chord diagram</h2>
                  <p class="table-caption">Sender-receiver overview for the selected group.</p>
                  ${{panel.circos_link ? `<div class="plot-frame"><img src="${{panel.circos_link}}" alt="LIANA chord diagram for ${{panel.group}}" /></div>` : '<p class="small">No LIANA chord diagram is available for this group.</p>'}}
                </article>
              </div>
              <article class="card" style="margin-top:18px;">
                <h2>Top sender-receiver pairs</h2>
                <p class="table-caption">Prioritized interaction pairs for the selected group.</p>
                ${{panel.top_pairs_link ? `<div class="plot-frame"><img src="${{panel.top_pairs_link}}" alt="Top LIANA sender receiver pairs for ${{panel.group}}" /></div>` : '<p class="small">No prioritized sender-receiver figure is available for this group.</p>'}}
              </article>
              <article class="card" style="margin-top:18px;">
                <h2>Open compare view</h2>
                <p class="small">Cross-group summaries and comparative follow-up outputs are collected on the dedicated compare page.</p>
                <p style="margin-top:12px;"><a href="liana_compare.html">Open compare view</a></p>
              </article>
            ` : `
              <article class="card" style="margin-top:18px;">
                <h2>Open compare view</h2>
                <p class="small">Cross-group summaries and comparative follow-up outputs are collected on the dedicated compare page.</p>
                <p style="margin-top:12px;"><a href="liana_compare.html">Open compare view</a></p>
              </article>
            `
          }}
          <div class="stack">
            <article class="card">
              <h2>Aggregate ranking table</h2>
              <p class="table-caption">Showing the top ${{panel.aggregate_rows.length}} rows ranked by aggregate rank and mean rank. Full table rows for this group: ${{Number(panel.aggregate_total_rows || 0).toLocaleString()}}.</p>
              ${{renderTable(panel.aggregate_rows, [
                {{ key: 'source', label: 'Source' }},
                {{ key: 'target', label: 'Target' }},
                {{ key: 'ligand.complex', label: 'Ligand' }},
                {{ key: 'receptor.complex', label: 'Receptor' }},
                {{ key: 'aggregate_rank', label: 'Aggregate rank' }},
                {{ key: 'mean_rank', label: 'Mean rank' }},
              ])}}
            </article>
            <details class="card disclosure">
              <summary>
                <span>Raw interaction preview</span>
                <span class="summary-note">Collapsed by default</span>
              </summary>
              <div class="disclosure-body">
                <p class="table-caption">Showing the top ${{panel.raw_rows.length}} rows sorted by NATMI edge specificity, Connectome weight, and CellPhoneDB p-value. Full raw table rows for this group: ${{Number(panel.raw_total_rows || 0).toLocaleString()}}.</p>
              ${{renderTable(panel.raw_rows, [
                {{ key: 'natmi.source', label: 'Source' }},
                {{ key: 'natmi.target', label: 'Target' }},
                {{ key: 'natmi.ligand', label: 'Ligand' }},
                {{ key: 'natmi.receptor', label: 'Receptor' }},
                {{ key: 'natmi.edge_specificity', label: 'NATMI spec.' }},
                {{ key: 'connectome.weight_sc', label: 'Connectome' }},
                {{ key: 'logfc.logfc_comb', label: 'LogFC score' }},
                {{ key: 'sca.LRscore', label: 'SCA score' }},
              ])}}
                <p class="small" style="margin-top:14px;">Full raw LIANA tables can be heavy to render in-browser for large runs. Use the export below for complete review.</p>
              </div>
            </details>
          </div>
          <div class="card">
            <h2>Downloads</h2>
            <p><a href="${{panel.aggregate_link}}">Aggregate table</a> · <a href="${{panel.raw_link}}">Raw table</a></p>
          </div>
        `;
      }}

      const lianaSelect = document.getElementById('liana-group');
      lianaSelect.addEventListener('change', (event) => renderLianaPanel(event.target.value));
      renderLianaPanel(lianaSelect.value);
    </script>
    """
    return render_page("LIANA results", "liana", body, nav_disabled=data.get("nav_disabled"))


def render_liana_compare(data: dict[str, object], mode: str) -> str:
    liana_groups = data["liana_groups"]
    liana_summary = data["liana_summary"]
    liana_figure_assets = data["liana_figure_assets"]
    liana_compare_assets = data["liana_compare_assets"]

    body = page_hero(
        "LIANA comparison.",
        "This page collects condition-level LIANA comparisons, shared summaries, and comparative enrichment outputs.",
        "Cross-group figures and comparative enrichment outputs are grouped here so the group page can stay focused on one condition at a time.",
    )
    body += render_liana_subnav("compare")

    if not liana_groups:
        body += """
        <section class="card">
          <h2>Compare status</h2>
          <p class="small">No LIANA groups were detected for this run, so no comparison view is available.</p>
        </section>
        """
        return render_page("LIANA compare view", "liana", body, nav_disabled=data.get("nav_disabled"))

    comparison_bar = asset_link_or_none(mode, liana_figure_assets.get("global", {}).get("interaction_counts"))
    comparison_diff = asset_link_or_none(mode, liana_figure_assets.get("global", {}).get("interaction_difference_heatmap"))
    body += """
    <section class="card">
      <div class="section-head">
        <div>
          <h2>Cross-group summaries</h2>
          <p>These figures summarize condition-level shifts across the full LIANA run.</p>
        </div>
      </div>
      <div class="grid cols-2">
    """
    body += (
        f"""
        <article class="card">
          <h3>Interaction counts by group</h3>
          <div class="plot-frame"><img src="{comparison_bar}" alt="LIANA interaction counts by group" /></div>
        </article>
        """
        if comparison_bar
        else """
        <article class="card">
          <h3>Interaction counts by group</h3>
          <p class="small">No interaction count summary figure is available for this run.</p>
        </article>
        """
    )
    body += (
        f"""
        <article class="card">
          <h3>Interaction difference heatmap</h3>
          <div class="plot-frame"><img src="{comparison_diff}" alt="LIANA interaction difference heatmap" /></div>
        </article>
        """
        if comparison_diff
        else """
        <article class="card">
          <h3>Interaction difference heatmap</h3>
          <p class="small">No interaction difference heatmap is available for this run.</p>
        </article>
        """
    )
    body += """
      </div>
    </section>
    """

    body += """
    <section class="card">
      <div class="section-head">
        <div>
          <h2>Per-group spotlights</h2>
          <p>These compact group panels preserve selected-condition context alongside the cross-group summaries.</p>
        </div>
      </div>
      <div class="grid cols-2">
    """
    for group in liana_groups:
        group_summary = next((row for row in liana_summary if row.get("group") == group), {})
        group_assets = liana_figure_assets.get("by_group", {}).get(group, {})
        top_pairs = asset_link_or_none(mode, group_assets.get("top_pairs"))
        body += f"""
        <article class="card">
          <h3>{html.escape(group)} summary</h3>
          <p class="table-caption">Reported interactions: {fmt_int(group_summary.get("n_interactions", "0"))} · sender cell types: {fmt_int(group_summary.get("n_source_cells", "0"))} · receiver cell types: {fmt_int(group_summary.get("n_target_cells", "0"))}</p>
          {f'<div class="plot-frame"><img src="{top_pairs}" alt="Top LIANA sender receiver pairs for {html.escape(group)}" /></div>' if top_pairs else '<p class="small">No top sender-receiver figure is available for this group.</p>'}
          <p style="margin-top:12px;"><a href="liana.html">Open group view</a></p>
        </article>
        """
    body += """
      </div>
    </section>
    """

    compare_figures = liana_compare_assets.get("figures", {})
    has_compare_enrichment = bool(compare_figures)
    if has_compare_enrichment:
        group1_label = data["run_info"].get("group1", "Group 1")
        group2_label = data["run_info"].get("group2", "Group 2")
        figure_specs = [
            ("Group 1-specific ligand programs", group1_label, compare_figures.get("group1_specific_ligand")),
            ("Group 1-specific receptor programs", group1_label, compare_figures.get("group1_specific_receptor")),
            ("Group 2-specific ligand programs", group2_label, compare_figures.get("group2_specific_ligand")),
            ("Group 2-specific receptor programs", group2_label, compare_figures.get("group2_specific_receptor")),
            ("Shared prioritized ligands", "Shared", compare_figures.get("shared_prioritized_ligand")),
            ("Shared prioritized receptors", "Shared", compare_figures.get("shared_prioritized_receptor")),
        ]
        body += """
        <section class="card">
          <div class="section-head">
            <div>
              <h2>Comparative enrichment</h2>
              <p>These panels show LIANA follow-up enrichment outputs when they are generated by the pipeline.</p>
            </div>
          </div>
          <div class="grid cols-2">
        """
        for title, label, relative_path in figure_specs:
            if not relative_path:
                continue
            body += f"""
            <article class="card">
              <h3>{html.escape(title)}</h3>
              <p class="table-caption">{html.escape(label)} view</p>
              <div class="plot-frame"><img src="{asset_link(mode, relative_path)}" alt="{html.escape(title)}" /></div>
            </article>
            """
        body += """
          </div>
        </section>
        """

    compare_tables = liana_compare_assets.get("tables", {})
    compare_metadata = liana_compare_assets.get("metadata", {})
    if compare_tables or compare_metadata:
        links: list[str] = []
        for key, relative_path in compare_tables.items():
            links.append(f'<a href="{asset_link(mode, relative_path)}">{html.escape(Path(relative_path).name)}</a>')
        for key, relative_path in compare_metadata.items():
            links.append(f'<a href="{asset_link(mode, relative_path)}">{html.escape(Path(relative_path).name)}</a>')
        body += f"""
        <section class="card">
          <h2>Compare downloads</h2>
          <p>{' · '.join(links)}</p>
        </section>
        """

    return render_page("LIANA compare view", "liana", body, nav_disabled=data.get("nav_disabled"))


def render_downloads(data: dict[str, object], mode: str) -> str:
    current_page = (BUNDLE_DIR if mode == "bundle" else REPORT_DIR) / "downloads.html"
    groups = build_download_groups(mode)
    bundle_zip = detect_bundle_zip()
    bundle_zip_href = html.escape(relative_link(current_page.parent, bundle_zip))
    bundle_zip_name = html.escape(bundle_zip.name)
    page_note = (
        f'Automatic bundle zip: <a href="{bundle_zip_href}">{bundle_zip_name}</a>. '
        f'Expected location: <span class="mono">project output dir/{bundle_zip_name}</span>.'
    )
    body = page_hero(
        "Downloads and reproducibility assets.",
        "This page centralizes tables, figures, metadata, and logs for export and reproducibility.",
        page_note,
    )
    body += '<section class="download-groups">'
    for title, grouped_files in groups:
        body += render_download_section(
            current_page=current_page,
            section_title=title,
            grouped_files=grouped_files,
            open_by_default=False,
        )
    body += "</section>"
    return render_page("Demo project copy downloads", "downloads", body, nav_disabled=data.get("nav_disabled"))


def main() -> None:
    global SOURCE_DIR, TARGET_DIR, REPORT_DIR, BUNDLE_DIR

    args = parse_args()
    SOURCE_DIR = Path(args.source_dir).resolve()
    TARGET_DIR = Path(args.target_dir).resolve()
    REPORT_DIR = TARGET_DIR / "report"
    BUNDLE_DIR = TARGET_DIR / "report_bundle"

    copy_source = args.copy_source
    if copy_source is None:
      copy_source = SOURCE_DIR != TARGET_DIR

    ensure_copy(copy_source)
    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    previous_bundle_assets_dir: Path | None = None
    existing_bundle_assets = BUNDLE_DIR / "assets"
    if existing_bundle_assets.exists():
        snapshot_root = Path(tempfile.mkdtemp(prefix="report_bundle_assets_"))
        previous_bundle_assets_dir = snapshot_root / "assets"
        shutil.copytree(existing_bundle_assets, previous_bundle_assets_dir, dirs_exist_ok=True)

    project_summary = read_tsv(TARGET_DIR / "metadata" / "project_summary.tsv")
    eligibility = read_tsv(TARGET_DIR / "tables" / "celltype_eligibility.tsv")
    deg_rows = read_tsv(TARGET_DIR / "tables" / "deg" / "deg_filtered.tsv")
    deg_summary = read_tsv(TARGET_DIR / "metadata" / "deg_run_summary.tsv")
    deg_gprofiler_rows = read_tsv(TARGET_DIR / "tables" / "enrichment" / "deg" / "deg_findmarkers_gprofiler.tsv")
    deg_fgsea_rows = read_tsv(TARGET_DIR / "tables" / "enrichment" / "deg" / "deg_findmarkers_fgsea.tsv")
    pb_rows = read_tsv(TARGET_DIR / "tables" / "pseudobulk" / "pseudobulk_full.tsv")
    pb_count_summary = read_tsv(TARGET_DIR / "tables" / "pseudobulk" / "pseudobulk_count_summary.tsv")
    pb_design_summary = read_tsv(TARGET_DIR / "tables" / "pseudobulk" / "pseudobulk_design_summary.tsv")
    pb_fgsea_rows = read_tsv(TARGET_DIR / "tables" / "enrichment" / "deg" / "deg_pseudobulk_fgsea.tsv")
    pb_gprofiler_rows = read_tsv(TARGET_DIR / "tables" / "enrichment" / "deg" / "deg_pseudobulk_gprofiler.tsv")
    scenic_import_summary = read_tsv_first(
        [
            TARGET_DIR / "metadata" / "scenic_import_run_summary.tsv",
            BUNDLE_DIR / "assets" / "metadata" / "scenic_import_run_summary.tsv",
        ]
    )
    scenic_regulon_summary = read_tsv_first(
        [
            TARGET_DIR / "tables" / "scenic" / "scenic_regulon_summary_combined.tsv",
            BUNDLE_DIR / "assets" / "tables" / "scenic" / "scenic_regulon_summary_combined.tsv",
        ]
    )
    scenic_aucell_summary = read_tsv_first(
        [
            TARGET_DIR / "tables" / "scenic" / "scenic_aucell_group_summary.tsv",
            BUNDLE_DIR / "assets" / "tables" / "scenic" / "scenic_aucell_group_summary.tsv",
        ]
    )
    scenic_adjacency_summary = read_tsv_first(
        [
            TARGET_DIR / "tables" / "scenic" / "scenic_adjacency_summary.tsv",
            BUNDLE_DIR / "assets" / "tables" / "scenic" / "scenic_adjacency_summary.tsv",
        ]
    )
    scenic_diff_filtered = read_tsv_first(
        [
            TARGET_DIR / "tables" / "scenic" / "scenic_regulon_differential_filtered.tsv",
            BUNDLE_DIR / "assets" / "tables" / "scenic" / "scenic_regulon_differential_filtered.tsv",
        ]
    )
    scenic_diff_full = read_tsv_first(
        [
            TARGET_DIR / "tables" / "scenic" / "scenic_regulon_differential_full.tsv",
            BUNDLE_DIR / "assets" / "tables" / "scenic" / "scenic_regulon_differential_full.tsv",
        ]
    )
    scenic_target_gene_sets = read_tsv_first(
        [
            TARGET_DIR / "tables" / "scenic" / "scenic_target_gene_sets.tsv",
            BUNDLE_DIR / "assets" / "tables" / "scenic" / "scenic_target_gene_sets.tsv",
        ]
    )
    scenic_enrichment_summary = read_tsv_first(
        [
            TARGET_DIR / "metadata" / "scenic_enrichment_run_summary.tsv",
            BUNDLE_DIR / "assets" / "metadata" / "scenic_enrichment_run_summary.tsv",
        ]
    )
    scenic_enrichment_skips = read_tsv_first(
        [
            TARGET_DIR / "metadata" / "scenic_enrichment_skips.tsv",
            BUNDLE_DIR / "assets" / "metadata" / "scenic_enrichment_skips.tsv",
        ]
    )
    scenic_gprofiler_rows = read_tsv_first(
        [
            TARGET_DIR / "tables" / "enrichment" / "scenic" / "scenic_gprofiler.tsv",
            BUNDLE_DIR / "assets" / "tables" / "enrichment" / "scenic" / "scenic_gprofiler.tsv",
        ]
    )
    liana_summary = read_tsv(TARGET_DIR / "metadata" / "liana_run_summary.tsv")
    liana_groups = detect_liana_groups()
    liana_figure_assets = detect_liana_figure_assets()
    liana_compare_assets = detect_liana_compare_assets()
    liana_aggregate_tables = {
        group: read_tsv(TARGET_DIR / "tables" / "liana" / f"liana_{group}_aggregate.tsv")
        for group in liana_groups
    }
    liana_raw_tables = {
        group: read_tsv(TARGET_DIR / "tables" / "liana" / f"liana_{group}_raw.tsv")
        for group in liana_groups
    }
    run_info = read_kv_text(TARGET_DIR / "logs" / "run_info.txt")

    cell_types = [row["cell_type"] for row in eligibility] or ["Fibroblast"]
    mock_scenic: list[dict[str, str]] = []
    mock_liana: list[dict[str, str]] = []
    if args.include_mock_preview:
        mock_scenic, mock_liana = create_mock_outputs(cell_types)
    deg_hero_rel = first_existing_figure_relative_path(
        [
            find_figure_relative_path("deg_findMarkers", "findmarkers_volcano", cell_type)
            for cell_type in cell_types
        ]
    )
    pb_hero_rel = first_existing_figure_relative_path(
        [
            find_figure_relative_path("deg_pseudobulk", "pseudobulk_volcano", cell_type)
            for cell_type in cell_types
        ]
    )
    overview_celltype_umap_rel = get_overview_umap_relative_path("celltype")
    overview_group_umap_rel = get_overview_umap_relative_path("group")
    nav_disabled: set[str] = set()
    pseudobulk_ready = any(row.get("pseudobulk_eligible") == "TRUE" for row in eligibility)
    pseudobulk_has_outputs = bool(
        pb_rows
        or pb_count_summary
        or pb_design_summary
        or pb_fgsea_rows
        or pb_gprofiler_rows
    )
    if not (pseudobulk_ready and pseudobulk_has_outputs):
        nav_disabled.add("pseudobulk")

    data = {
        "project_summary": project_summary,
        "eligibility": eligibility,
        "deg_rows": deg_rows,
        "deg_summary": deg_summary,
        "deg_gprofiler_rows": deg_gprofiler_rows,
        "deg_fgsea_rows": deg_fgsea_rows,
        "pb_rows": pb_rows,
        "pb_count_summary": pb_count_summary,
        "pb_design_summary": pb_design_summary,
        "pb_fgsea_rows": pb_fgsea_rows,
        "pb_gprofiler_rows": pb_gprofiler_rows,
        "scenic_import_summary": scenic_import_summary,
        "scenic_regulon_summary": scenic_regulon_summary,
        "scenic_aucell_summary": scenic_aucell_summary,
        "scenic_adjacency_summary": scenic_adjacency_summary,
        "scenic_diff_filtered": scenic_diff_filtered,
        "scenic_diff_full": scenic_diff_full,
        "scenic_target_gene_sets": scenic_target_gene_sets,
        "scenic_enrichment_summary": scenic_enrichment_summary,
        "scenic_enrichment_skips": scenic_enrichment_skips,
        "scenic_gprofiler_rows": scenic_gprofiler_rows,
        "liana_summary": liana_summary,
        "liana_groups": liana_groups,
        "liana_figure_assets": liana_figure_assets,
        "liana_compare_assets": liana_compare_assets,
        "liana_aggregate_tables": liana_aggregate_tables,
        "liana_raw_tables": liana_raw_tables,
        "run_info": run_info,
        "mock_scenic": mock_scenic,
        "mock_liana": mock_liana,
        "has_mock_preview": args.include_mock_preview,
        "nav_disabled": nav_disabled,
        "figures": {
            "overview": {
                "celltype": {
                    "report": asset_link_or_none("report", overview_celltype_umap_rel),
                    "bundle": asset_link_or_none("bundle", overview_celltype_umap_rel),
                },
                "group": {
                    "report": asset_link_or_none("report", overview_group_umap_rel),
                    "bundle": asset_link_or_none("bundle", overview_group_umap_rel),
                },
            },
            "deg_volcano": {
                "report": asset_link_or_none("report", deg_hero_rel),
                "bundle": asset_link_or_none("bundle", deg_hero_rel),
            },
            "pb_volcano": {
                "report": asset_link_or_none("report", pb_hero_rel),
                "bundle": asset_link_or_none("bundle", pb_hero_rel),
            },
        },
    }

    report_pages = {
        "index.html": render_overview(data, "report"),
        "deg.html": render_deg(data, "report"),
        "pseudobulk.html": render_pseudobulk(data, "report"),
        "scenic.html": render_scenic(data, "report"),
        "liana.html": render_liana(data, "report"),
        "liana_compare.html": render_liana_compare(data, "report"),
        "downloads.html": render_downloads(data, "report"),
    }

    for filename, contents in report_pages.items():
        (REPORT_DIR / filename).write_text(contents, encoding="utf-8")

    stage_bundle_assets(previous_bundle_assets_dir)
    bundle_pages = {
        "index.html": render_overview(data, "bundle"),
        "deg.html": render_deg(data, "bundle"),
        "pseudobulk.html": render_pseudobulk(data, "bundle"),
        "scenic.html": render_scenic(data, "bundle"),
        "liana.html": render_liana(data, "bundle"),
        "liana_compare.html": render_liana_compare(data, "bundle"),
        "downloads.html": render_downloads(data, "bundle"),
    }

    for filename, contents in bundle_pages.items():
        (BUNDLE_DIR / filename).write_text(contents, encoding="utf-8")

    print(f"Built report in {REPORT_DIR}")
    print(f"Built deployable bundle in {BUNDLE_DIR}")


if __name__ == "__main__":
    main()
