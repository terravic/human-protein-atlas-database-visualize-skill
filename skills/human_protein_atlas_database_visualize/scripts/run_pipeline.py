# Copyright 2026 Project Contributors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Unified end-to-end pipeline orchestrator for Human Protein Atlas Database Visualize."""

from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
import sys
import tempfile
from typing import Any, Dict, List, Optional

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import generate_dashboard as gd  # noqa: E402
import hpa_cli  # noqa: E402
import visualize_concordance as vc  # noqa: E402
import visualize_subcellular as vs  # noqa: E402
import visualize_tissue_ihc as vt  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("run_pipeline")


def _write_json(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _display_rel_path(path: Path, root: Path) -> Path:
    try:
        return path.resolve().relative_to(root.resolve())
    except ValueError:
        return Path(path.name)


def _atomic_write_text(path: Path, text: str) -> None:
    """Write text atomically via a same-directory temporary file and os.replace."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp_path, path)
    except Exception:
        try:
            tmp_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise


def _sync_root_dashboards(workspace_root: Path, dashboard_path: Path, dashboard_html: str) -> None:
    resolved_dashboard = dashboard_path.resolve()
    for candidate in (
        workspace_root / "dashboard.html",
        workspace_root / "skills" / "human_protein_atlas_database_visualize" / "dashboard.html",
    ):
        if candidate.parent.exists() and candidate.resolve() != resolved_dashboard:
            _atomic_write_text(candidate, dashboard_html)


def _format_summary(
    *,
    target_gene: str,
    target_ensembl: str,
    dashboard_payload: Dict[str, Any],
    subcellular_enriched: Dict[str, Any],
    tissue_enriched: Dict[str, Any],
    concordance: Dict[str, Any],
    rel_dashboard_path: Path,
) -> str:
    top_systems = [
        f"{m['organ_system']} ({m['organ_score']:.2f})"
        for m in tissue_enriched.get("ranked_organ_systems", [])[:3]
    ]
    main_locs = ", ".join(subcellular_enriched.get("main_locations", [])) or "None"
    return "\n".join([
        "=" * 78,
        "HUMAN PROTEIN ATLAS DATABASE VISUALIZE - PIPELINE SUMMARY",
        "=" * 78,
        f"Gene Symbol              : {target_gene}",
        f"Ensembl Gene ID          : {target_ensembl}",
        f"UniProt Accession        : {dashboard_payload.get('uniprot_id', 'N/A')}",
        f"Main Subcellular Locs    : {main_locs}",
        f"Normal Tissues Profiled  : {tissue_enriched.get('total_tissues_profiled', 0)}",
        f"Top Expressing Systems   : {', '.join(top_systems) if top_systems else 'None'}",
        f"RNA-Protein Concordance  : {concordance.get('concordance_score', 0.0):.2f} ({concordance.get('concordance_classification', '')})",
        f"Dashboard Artifact Path  : {rel_dashboard_path}",
        "-" * 78,
        "Citations (CC BY-SA 4.0):",
        "  1. Uhlen, M. et al. Tissue-based map of the human proteome. Science 347, 1260419 (2015). doi:10.1126/science.1260419.",
        "  2. Thul, P. J. et al. A subcellular map of the human proteome. Science 356, eaal3321 (2017). doi:10.1126/science.aal3321.",
        "Disclaimer:",
        "  HPA expression levels, antibody staining, and subcellular localizations are experimental research data derived from cell lines and human tissue microarrays. They are intended for scientific research and must not be used as clinical diagnostic or medical guidance.",
        "=" * 78,
    ])


def run_pipeline(
    gene: Optional[str] = None,
    ensembl_id: Optional[str] = None,
    tissues: Optional[List[str]] = None,
    output_dir: str = "./output",
    mock: bool = False,
    update_root_dashboard: bool = False,
) -> Path:
    """Execute the complete HPA query, enrichment, concordance, and dashboard pipeline."""
    workspace_root = hpa_cli.resolve_workspace_root()
    license_path = hpa_cli.verify_license_guard()
    logger.info("Verified HPA license guard at %s", _display_rel_path(license_path, workspace_root))

    if gene is None and ensembl_id is None:
        raise ValueError("Either --gene (-g) or --ensembl_id (-e) must be specified.")
    if not isinstance(output_dir, str) or not output_dir.strip():
        raise ValueError("Output directory (--output_dir) must be a non-empty path.")

    explicit_ensembl = hpa_cli._validate_ensembl_id(str(ensembl_id)) if ensembl_id is not None else None

    out_dir = Path(output_dir).resolve()

    # Share one client across live calls so the 2.0 QPS throttle applies across pipeline stages.
    http_client = None if mock else hpa_cli.RateLimitedHttpClient(qps=2.0)

    resolved: Optional[Dict[str, Any]] = None
    if gene is not None:
        resolved = hpa_cli.resolve_ensembl_id(gene, mock=mock, client=http_client)
        target_ensembl = resolved["ensembl_id"]
        if explicit_ensembl is not None and target_ensembl != explicit_ensembl:
            raise ValueError(
                f"Conflicting inputs: --gene '{gene}' resolved to '{target_ensembl}', "
                f"which does not match --ensembl_id '{explicit_ensembl}'."
            )
        target_gene = resolved.get("gene_symbol", gene.strip().upper())
    else:
        assert explicit_ensembl is not None
        target_ensembl = explicit_ensembl
        target_gene = target_ensembl

    out_dir.mkdir(parents=True, exist_ok=True)
    if resolved is not None:
        _write_json(out_dir / "resolved_id.json", resolved)

    atlas_entry = hpa_cli.get_atlas_entry(target_ensembl, mock=mock, client=http_client)
    if atlas_entry.get("Gene"):
        target_gene = str(atlas_entry["Gene"])
    _write_json(out_dir / "atlas_entry.json", atlas_entry)

    tissue_ihc = hpa_cli.get_tissue_expression(target_ensembl, tissues=tissues, mock=mock, client=http_client)
    _write_json(out_dir / "tissue_ihc.json", tissue_ihc)

    subcellular_raw = hpa_cli.get_subcellular_location(target_ensembl, mock=mock, client=http_client)
    _write_json(out_dir / "subcellular_raw.json", subcellular_raw)

    subcellular_enriched = vs.enrich_subcellular_data(subcellular_raw)
    subcellular_svg = vs.render_subcellular_svg(subcellular_enriched)
    _write_json(out_dir / "subcellular_enriched.json", subcellular_enriched)
    (out_dir / "subcellular_map.html").write_text(subcellular_svg + "\n", encoding="utf-8")

    tissue_enriched = vt.analyze_tissue_ihc(tissue_ihc)
    tissue_html = vt.render_tissue_ihc_html(tissue_enriched)
    _write_json(out_dir / "tissue_ihc_enriched.json", tissue_enriched)
    (out_dir / "tissue_ihc_atlas.html").write_text(tissue_html + "\n", encoding="utf-8")

    concordance = vc.evaluate_concordance(atlas_entry, tissue_ihc)
    concordance_html = vc.render_concordance_html(concordance)
    _write_json(out_dir / "concordance_summary.json", concordance)
    (out_dir / "concordance_matrix.html").write_text(concordance_html + "\n", encoding="utf-8")

    dashboard_payload = gd.build_dashboard_payload(
        gene_symbol=target_gene,
        atlas_entry=atlas_entry,
        subcellular_data=subcellular_enriched,
        tissue_data=tissue_enriched,
        concordance_data=concordance,
    )
    dashboard_html = gd.render_dashboard_html(dashboard_payload)
    dashboard_path = out_dir / "dashboard.html"
    dashboard_path.write_text(dashboard_html, encoding="utf-8")

    if update_root_dashboard:
        _sync_root_dashboards(workspace_root, dashboard_path, dashboard_html)

    print(
        _format_summary(
            target_gene=target_gene,
            target_ensembl=target_ensembl,
            dashboard_payload=dashboard_payload,
            subcellular_enriched=subcellular_enriched,
            tissue_enriched=tissue_enriched,
            concordance=concordance,
            rel_dashboard_path=_display_rel_path(dashboard_path, workspace_root),
        )
    )
    return dashboard_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="run_pipeline.py",
        description="Unified end-to-end HPA query, spatial mapping, and dashboard generation pipeline.",
    )
    parser.add_argument("-g", "--gene", type=str, default=None, help="HGNC gene symbol (e.g., TP53, ERBB2).")
    parser.add_argument("-e", "--ensembl_id", type=str, default=None, help="Ensembl gene ID (e.g., ENSG00000141510).")
    parser.add_argument("-t", "--tissues", type=str, default=None, help="Comma-separated tissue filter list.")
    parser.add_argument("-o", "--output_dir", type=str, required=True, help="Output directory for JSON and dashboard.html.")
    parser.add_argument("--mock", action="store_true", help="Run deterministic offline pipeline using sample_data/ fixtures.")
    parser.add_argument(
        "--update-root-dashboard",
        action="store_true",
        help="Also copy the compiled dashboard.html to the workspace root and nested skill directory.",
    )
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
        tissue_list = hpa_cli._parse_tissues_arg(args.tissues)
        run_pipeline(
            gene=args.gene,
            ensembl_id=args.ensembl_id,
            tissues=tissue_list,
            output_dir=args.output_dir,
            mock=args.mock,
            update_root_dashboard=args.update_root_dashboard,
        )
        return 0
    except Exception as exc:
        logger.error("Pipeline execution failed: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
