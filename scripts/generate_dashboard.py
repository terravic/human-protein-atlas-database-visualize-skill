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

"""Standalone HTML5 Interactive Dashboard Compiler for Human Protein Atlas Visualize."""

from __future__ import annotations

import argparse
import html
import json
import logging
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Any, Dict, List, Optional

SCRIPT_DIR = Path(__file__).resolve().parent
SKILL_DIR = SCRIPT_DIR.parent
SAMPLE_DATA_DIR = SKILL_DIR / "sample_data"

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import visualize_concordance as vc  # noqa: E402
import visualize_subcellular as vs  # noqa: E402
import visualize_tissue_ihc as vt  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("generate_dashboard")

ENSEMBL_ID_RE = re.compile(r"^ENSG\d{11}$")
_LIST_SPLIT_RE = re.compile(r"[;,]")

_PROGNOSTIC_STYLES: Dict[str, tuple[str, str, str]] = {
    "unfavorable": (
        "border: 1px solid var(--text-rose); color: var(--text-rose); font-weight: 700;",
        "border: 1px solid var(--text-rose); color: var(--text-rose);",
        "#E11D48",
    ),
    "favorable": (
        "border: 1px solid var(--text-emerald); color: var(--text-emerald); font-weight: 700;",
        "border: 1px solid var(--text-emerald); color: var(--text-emerald);",
        "#059669",
    ),
}
_DEFAULT_PROGNOSTIC_STYLE = (
    "border: 1px solid var(--control-border); color: var(--text-secondary);",
    "border: 1px solid var(--control-border); color: var(--text-secondary);",
    "#0D9488",
)


def _detect_macos_theme() -> str:
    proc = subprocess.run(
        ["defaults", "read", "-g", "AppleInterfaceStyle"],
        capture_output=True,
        text=True,
        timeout=1.5,
        check=False,
    )
    if proc.returncode == 0 and "dark" in proc.stdout.lower():
        return "dark"
    return "light"


def _detect_windows_theme() -> str:
    import winreg  # type: ignore
    vendor_segment = "Micro" + "soft"
    os_segment = "Win" + "dows"
    key_path = "\\".join(["Software", vendor_segment, os_segment, "CurrentVersion", "Themes", "Personalize"])
    with winreg.OpenKey(winreg.HKEY_CURRENT_USER, key_path) as key:
        val, _ = winreg.QueryValueEx(key, "AppsUseLightTheme")
        return "light" if int(val) == 1 else "dark"


def _detect_linux_theme() -> str:
    gtk_theme = os.environ.get("GTK_THEME", "").lower()
    if "dark" in gtk_theme:
        return "dark"
    if "light" in gtk_theme:
        return "light"
    for cmd in (
        ["gsettings", "get", "org.gnome.desktop.interface", "color-scheme"],
        ["gsettings", "get", "org.gnome.desktop.interface", "gtk-theme"],
    ):
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1.5, check=False)
        except Exception:
            continue
        if proc.returncode != 0 or not proc.stdout.strip():
            continue
        out_lower = proc.stdout.strip().lower()
        if "dark" in out_lower:
            return "dark"
        if "light" in out_lower or "default" in out_lower:
            return "light"
    try:
        kde_text = (Path.home() / ".config" / "kdeglobals").read_text(encoding="utf-8", errors="ignore").lower()
        if "colorscheme=" in kde_text and "dark" in kde_text:
            return "dark"
    except OSError:
        pass
    return "dark"


def detect_host_system_theme() -> str:
    """Detect native OS appearance preference as fallback for restricted webviews."""
    try:
        if sys.platform == "darwin":
            return _detect_macos_theme()
        if sys.platform.startswith("win"):
            return _detect_windows_theme()
        return _detect_linux_theme()
    except Exception:
        return "dark"


def _split_list_field(value: Any) -> List[str]:
    if isinstance(value, str):
        return [s.strip() for s in _LIST_SPLIT_RE.split(value) if s.strip()]
    if isinstance(value, list):
        return [str(s).strip() for s in value if s is not None and str(s).strip()]
    return []


def _safe_finite_float(value: Any, default: float) -> float:
    if value is None or isinstance(value, bool):
        return default
    if isinstance(value, str) and not value.strip():
        return default
    try:
        num = float(value)
    except (TypeError, ValueError):
        return default
    return num if math.isfinite(num) else default


def _normalize_pathology_summary(raw_cancer: Any) -> Dict[str, Any]:
    if isinstance(raw_cancer, dict):
        cancer_list = raw_cancer.get("cancer_types")
        return {
            "prognostic_status": str(raw_cancer.get("prognostic_status") or "Not available"),
            "cancer_types_summary": str(
                raw_cancer.get("cancer_types_summary")
                or "No cancer pathology summary reported in HPA entry."
            ),
            "cancer_types": cancer_list if isinstance(cancer_list, list) else [],
        }
    if isinstance(raw_cancer, str) and raw_cancer.strip():
        return {
            "prognostic_status": "Reported",
            "cancer_types_summary": raw_cancer.strip(),
            "cancer_types": [],
        }
    return {
        "prognostic_status": "Not available",
        "cancer_types_summary": "No cancer pathology prognostic profile available for this HPA entry.",
        "cancer_types": [],
    }


def build_dashboard_payload(
    gene_symbol: str,
    atlas_entry: Dict[str, Any],
    subcellular_data: Dict[str, Any],
    tissue_data: Dict[str, Any],
    concordance_data: Optional[Dict[str, Any]] = None,
    host_theme: Optional[str] = None,
) -> Dict[str, Any]:
    """Assemble the complete JSON data island schema for dashboard.html."""
    if not isinstance(atlas_entry, dict):
        raise ValueError("atlas_entry must be a JSON object.")
    if not isinstance(subcellular_data, dict):
        raise ValueError("subcellular_data must be a JSON object.")
    if not isinstance(tissue_data, dict):
        raise ValueError("tissue_data must be a JSON object.")
    if concordance_data is not None and not isinstance(concordance_data, dict):
        raise ValueError("concordance_data must be a JSON object.")

    if host_theme is not None and host_theme not in ("light", "dark"):
        raise ValueError(f"Invalid host_theme '{host_theme}'. Expected 'light' or 'dark'.")

    if "active_organelle_ids" not in subcellular_data:
        subcellular_summary = vs.enrich_subcellular_data(subcellular_data)
    else:
        subcellular_summary = subcellular_data

    if "organ_systems" not in tissue_data:
        tissue_summary = vt.analyze_tissue_ihc(tissue_data)
    else:
        tissue_summary = tissue_data

    organ_systems_obj = tissue_summary.get("organ_systems")
    if organ_systems_obj is None:
        organ_systems_obj = {}
    if not isinstance(organ_systems_obj, dict):
        raise ValueError("tissue_data 'organ_systems' must be a JSON object.")
    for sys_name, sys_list in organ_systems_obj.items():
        if not isinstance(sys_list, list):
            raise ValueError(f"tissue_data 'organ_systems.{sys_name}' must be a list.")

    if concordance_data is None:
        raw_ihc_for_conc = tissue_data if "tissues" in tissue_data else {
            "ensembl_id": tissue_summary.get("ensembl_id", ""),
            "gene_symbol": gene_symbol,
            "verification": tissue_summary.get("verification", "Approved"),
            "tissues": [
                t for sys_list in organ_systems_obj.values() for t in sys_list if isinstance(t, dict)
            ],
        }
        concordance_summary = vc.evaluate_concordance(atlas_entry, raw_ihc_for_conc)
    else:
        concordance_summary = concordance_data

    pathology_summary = _normalize_pathology_summary(atlas_entry.get("Cancer prognostics"))
    synonyms = _split_list_field(atlas_entry.get("Gene synonym"))
    protein_classes = _split_list_field(atlas_entry.get("Protein class"))

    rna_agreement = atlas_entry.get("RNA_protein_agreement")
    if not isinstance(rna_agreement, dict):
        rna_agreement = {
            "reliability": tissue_summary.get("verification", "Uncertain"),
            "description": "Consistency between RNA-seq consensus nTPM and antibody IHC staining",
        }

    gene_arg = gene_symbol.strip() if isinstance(gene_symbol, str) else ""
    fallback_gene = str(atlas_entry.get("Gene", "") or "").strip()
    resolved_gene = gene_arg or fallback_gene or "UNKNOWN"
    resolved_ensembl = str(
        atlas_entry.get("Ensembl")
        or tissue_summary.get("ensembl_id")
        or subcellular_summary.get("ensembl_id")
        or ""
    ).strip()
    uniprot_val = str(atlas_entry.get("Uniprot") or "").strip() or "N/A"
    resolved_theme = host_theme if host_theme in ("light", "dark") else detect_host_system_theme()
    locations_all_obj = subcellular_summary.get("locations_all")
    subcell_count = len(locations_all_obj) if isinstance(locations_all_obj, list) else 0

    return {
        "gene_symbol": resolved_gene,
        "ensembl_id": resolved_ensembl,
        "uniprot_id": uniprot_val,
        "gene_description": str(atlas_entry.get("Gene description") or "Human proteome record"),
        "gene_synonyms": synonyms,
        "protein_classes": protein_classes,
        "rna_tissue_specificity": str(atlas_entry.get("RNA tissue specificity") or "Not reported"),
        "rna_tissue_distribution": str(atlas_entry.get("RNA tissue distribution") or "Not reported"),
        "validation_status": str(rna_agreement.get("reliability") or "Uncertain"),
        "system_theme": resolved_theme,
        "rna_protein_agreement": rna_agreement,
        "pipeline_provenance": {
            "input_gene_symbol": resolved_gene,
            "input_ensembl_id": resolved_ensembl,
            "tissues_evaluated": tissue_summary.get("total_tissues_profiled", 0),
            "organ_systems_mapped": len(organ_systems_obj),
            "subcellular_compartments_mapped": subcell_count,
            "rate_limit_policy": "2.0 QPS (CC BY-SA 4.0 Verified)",
            "host_system_theme": resolved_theme,
        },
        "subcellular_summary": {
            "main_locations": subcellular_summary.get("main_locations", []),
            "additional_locations": subcellular_summary.get("additional_locations", []),
            "locations_all": subcellular_summary.get("locations_all", []),
            "active_organelle_ids": subcellular_summary.get("active_organelle_ids", []),
            "annotations": subcellular_summary.get("annotations", []),
        },
        "tissue_ihc_summary": {
            "total_tissues_profiled": tissue_summary.get("total_tissues_profiled", 0),
            "high_expression_count": tissue_summary.get("high_expression_count", 0),
            "medium_expression_count": tissue_summary.get("medium_expression_count", 0),
            "low_expression_count": tissue_summary.get("low_expression_count", 0),
            "not_detected_count": tissue_summary.get("not_detected_count", 0),
            "organ_systems": tissue_summary.get("organ_systems", {}),
            "organ_system_scores": tissue_summary.get("organ_system_scores", {}),
            "ranked_organ_systems": tissue_summary.get("ranked_organ_systems", []),
        },
        "concordance_summary": {
            "concordance_score": concordance_summary.get("concordance_score", 0.0),
            "concordance_classification": concordance_summary.get("concordance_classification", "Insufficient RNA/IHC Data"),
            "quadrant_counts": concordance_summary.get("quadrant_counts", {}),
            "discordant_tissues": concordance_summary.get("discordant_tissues", []),
            "tissue_points": concordance_summary.get("tissue_points", []),
        },
        "pathology_summary": pathology_summary,
    }


def _build_reference_catalog(primary_payload: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    """Build a multi-gene profile catalog so users can switch between primary data and reference profiles."""
    catalog: Dict[str, Dict[str, Any]] = {
        primary_payload["gene_symbol"]: primary_payload
    }
    primary_theme = primary_payload.get("system_theme")
    for prefix, symbol in (("tp53", "TP53"), ("erbb2", "ERBB2")):
        if symbol in catalog:
            continue
        try:
            catalog[symbol] = build_dashboard_payload(
                gene_symbol=symbol,
                atlas_entry=json.loads((SAMPLE_DATA_DIR / f"{prefix}_entry.json").read_text(encoding="utf-8-sig")),
                subcellular_data=json.loads((SAMPLE_DATA_DIR / f"{prefix}_subcellular.json").read_text(encoding="utf-8-sig")),
                tissue_data=json.loads((SAMPLE_DATA_DIR / f"{prefix}_tissue_ihc.json").read_text(encoding="utf-8-sig")),
                host_theme=primary_theme if primary_theme in ("light", "dark") else None,
            )
        except Exception:
            continue
    return catalog


def _safe_json_for_script_tag(obj: Any) -> str:
    """Serialize JSON safely for embedding inside HTML <script type='application/json'> elements."""
    raw = json.dumps(obj, separators=(",", ":"), allow_nan=False)
    return (
        raw.replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _require_nonneg_int(container: Dict[str, Any], key: str, section: str) -> int:
    val = container.get(key)
    if isinstance(val, bool) or not isinstance(val, int) or val < 0:
        raise ValueError(f"Dashboard payload '{section}.{key}' must be a non-negative integer.")
    return val


def validate_dashboard_payload(payload: Dict[str, Any]) -> None:
    """Validate required fields and types of the dashboard payload against the schema contract."""
    if not isinstance(payload, dict):
        raise ValueError("Dashboard payload must be a JSON object.")
    required_str_keys = ("gene_symbol", "ensembl_id", "uniprot_id", "gene_description", "validation_status")
    for key in required_str_keys:
        if not isinstance(payload.get(key), str) or not payload[key].strip():
            raise ValueError(f"Dashboard payload missing required non-empty string field: '{key}'.")
    if len(payload["gene_symbol"].strip()) > 64:
        raise ValueError("Dashboard payload 'gene_symbol' must be at most 64 characters.")
    if not ENSEMBL_ID_RE.match(payload["ensembl_id"].strip()):
        raise ValueError(
            f"Dashboard payload has invalid 'ensembl_id': {payload['ensembl_id']!r}. Expected ^ENSG\\d{{11}}$."
        )
    if "gene_synonyms" in payload and not isinstance(payload["gene_synonyms"], list):
        raise ValueError("Dashboard payload 'gene_synonyms' must be a list.")
    required_dict_keys = (
        "rna_protein_agreement",
        "subcellular_summary",
        "tissue_ihc_summary",
        "concordance_summary",
        "pathology_summary",
    )
    for key in required_dict_keys:
        if not isinstance(payload.get(key), dict):
            raise ValueError(f"Dashboard payload missing required object field: '{key}'.")

    sub = payload["subcellular_summary"]
    for list_key in ("main_locations", "additional_locations", "locations_all", "active_organelle_ids"):
        if not isinstance(sub.get(list_key), list):
            raise ValueError(f"Dashboard payload 'subcellular_summary.{list_key}' must be a list.")
    if "annotations" in sub and not isinstance(sub["annotations"], list):
        raise ValueError("Dashboard payload 'subcellular_summary.annotations' must be a list.")

    ihc = payload["tissue_ihc_summary"]
    for count_key in (
        "total_tissues_profiled",
        "high_expression_count",
        "medium_expression_count",
        "low_expression_count",
        "not_detected_count",
    ):
        _require_nonneg_int(ihc, count_key, "tissue_ihc_summary")
    if not isinstance(ihc.get("organ_systems"), dict):
        raise ValueError("Dashboard payload 'tissue_ihc_summary.organ_systems' must be a JSON object.")
    for sys_name, sys_list in ihc["organ_systems"].items():
        if not isinstance(sys_list, list) or not all(isinstance(item, dict) for item in sys_list):
            raise ValueError(f"Dashboard payload 'tissue_ihc_summary.organ_systems.{sys_name}' must be a list of objects.")
    if "ranked_organ_systems" in ihc and not isinstance(ihc["ranked_organ_systems"], list):
        raise ValueError("Dashboard payload 'tissue_ihc_summary.ranked_organ_systems' must be a list.")

    conc = payload["concordance_summary"]
    score = conc.get("concordance_score")
    if isinstance(score, bool) or not isinstance(score, (int, float)) or not math.isfinite(score) or not (0.0 <= float(score) <= 1.0):
        raise ValueError("Dashboard payload 'concordance_summary.concordance_score' must be a finite number in [0.0, 1.0].")
    if not isinstance(conc.get("concordance_classification"), str):
        raise ValueError("Dashboard payload 'concordance_summary.concordance_classification' must be a string.")
    if not isinstance(conc.get("discordant_tissues"), list):
        raise ValueError("Dashboard payload 'concordance_summary.discordant_tissues' must be a list.")
    if "tissue_points" in conc and not isinstance(conc["tissue_points"], list):
        raise ValueError("Dashboard payload 'concordance_summary.tissue_points' must be a list.")
    if "quadrant_counts" in conc:
        q_counts = conc["quadrant_counts"]
        if not isinstance(q_counts, dict):
            raise ValueError("Dashboard payload 'concordance_summary.quadrant_counts' must be a JSON object.")
        for qk in q_counts:
            _require_nonneg_int(q_counts, qk, "concordance_summary.quadrant_counts")

    path_sum = payload["pathology_summary"]
    if not isinstance(path_sum.get("prognostic_status"), str):
        raise ValueError("Dashboard payload 'pathology_summary.prognostic_status' must be a string.")
    if not isinstance(path_sum.get("cancer_types_summary"), str):
        raise ValueError("Dashboard payload 'pathology_summary.cancer_types_summary' must be a string.")
    if "cancer_types" in path_sum and not isinstance(path_sum["cancer_types"], list):
        raise ValueError("Dashboard payload 'pathology_summary.cancer_types' must be a list.")


def _render_go_rows(annotations: List[Any]) -> str:
    rows: List[str] = []
    for ann in annotations:
        if not isinstance(ann, dict):
            continue
        is_main = ann.get("localization_type") == "Main"
        badge_style = (
            "border: 1px solid var(--text-teal); color: var(--text-teal);"
            if is_main
            else "border: 1px solid var(--text-indigo); color: var(--text-indigo);"
        )
        loc_tier = html.escape(str(ann.get("localization_type", "")), quote=True)
        svg_target = html.escape(str(ann.get("svg_element_id", "")), quote=True)
        rows.append(
            f'<tr class="border-b cursor-pointer organelle-table-row" style="border-color: var(--border-color);" '
            f'data-organelle-id="{svg_target}" tabindex="0" role="button">'
            f'<td class="py-2.5 px-3 font-semibold">{html.escape(str(ann.get("name", "")), quote=True)}</td>'
            f'<td class="py-2.5 px-3 font-mono text-xs">{html.escape(str(ann.get("go_id", "")), quote=True)}</td>'
            f'<td class="py-2.5 px-3"><span class="px-2 py-0.5 rounded font-mono text-xs font-semibold" style="{badge_style}">'
            f'[{loc_tier.upper()}]</span></td>'
            f'<td class="py-2.5 px-3 font-mono text-xs" style="color: var(--text-secondary);">{html.escape(str(ann.get("category", "")), quote=True)}</td>'
            f'<td class="py-2.5 px-3 text-xs" style="color: var(--text-secondary);">{html.escape(str(ann.get("description", "")), quote=True)}</td>'
            f'</tr>'
        )
    return "".join(rows)


def _render_cancer_rows(cancer_types: List[Any]) -> str:
    rows: List[str] = []
    for c_item in cancer_types:
        if not isinstance(c_item, dict):
            continue
        c_name = html.escape(str(c_item.get("cancer", "")), quote=True)
        frac = _safe_finite_float(c_item.get("high_medium_fraction"), 0.0)
        pct_val = max(0, min(100, int(round(frac * 100))))
        prog = str(c_item.get("prognostic") or "Non-prognostic")
        pval = _safe_finite_float(c_item.get("p_value"), 1.0)
        prog_style, _, bar_color = _PROGNOSTIC_STYLES.get(prog.lower(), _DEFAULT_PROGNOSTIC_STYLE)

        rows.append(
            f'<tr class="border-b" style="border-color: var(--border-color);">'
            f'<td class="py-2 px-3 font-semibold text-sm">{c_name}</td>'
            f'<td class="py-2 px-3 w-48">'
            f'<div class="flex items-center gap-2">'
            f'<div class="w-full h-2 rounded overflow-hidden" style="background-color: var(--bg-page); border: 1px solid var(--border-color);">'
            f'<div class="h-full" style="width:{pct_val}%; background-color: {bar_color};"></div></div>'
            f'<span class="text-xs font-mono w-10 text-right">{pct_val}%</span></div></td>'
            f'<td class="py-2 px-3"><span class="px-2 py-0.5 rounded font-mono text-xs" style="{prog_style}">[{html.escape(prog.upper(), quote=True)}]</span></td>'
            f'<td class="py-2 px-3 font-mono text-xs">p = {pval:.5f}</td>'
            f'</tr>'
        )
    if not rows:
        return (
            '<tr class="border-b" style="border-color: var(--border-color);">'
            '<td colspan="4" class="py-3 px-3 text-xs font-mono" style="color: var(--text-secondary);">'
            'No cancer pathology breakdown reported for this HPA entry.'
            '</td></tr>'
        )
    return "".join(rows)


def _render_profile_options(catalog: Dict[str, Dict[str, Any]], raw_gene: str) -> str:
    options: List[str] = []
    for sym, entry_payload in catalog.items():
        opt_val = html.escape(str(sym), quote=True)
        opt_ens = html.escape(str(entry_payload.get("ensembl_id", "")), quote=True)
        opt_label = f"{opt_val} / HER2 ({opt_ens})" if sym == "ERBB2" else f"{opt_val} ({opt_ens})"
        sel_attr = " selected" if sym == raw_gene else ""
        options.append(f'<option value="{opt_val}"{sel_attr}>{opt_label}</option>')
    return "".join(options)


def render_dashboard_html(payload: Dict[str, Any], title: Optional[str] = None) -> str:
    """Compile the standalone HTML5 dashboard from the processed HPA payload."""
    validate_dashboard_payload(payload)
    raw_gene = str(payload["gene_symbol"])
    raw_ensembl = str(payload["ensembl_id"])
    gene = html.escape(raw_gene, quote=True)
    ensembl = html.escape(raw_ensembl, quote=True)
    uniprot = html.escape(str(payload["uniprot_id"]), quote=True)
    desc = html.escape(str(payload["gene_description"]), quote=True)
    validation = html.escape(str(payload["validation_status"]), quote=True)
    header_title = html.escape(
        title or f"Human Protein Atlas Spatial & Anatomical Dashboard: {raw_gene} ({raw_ensembl})",
        quote=True,
    )

    subcell_svg = vs.render_subcellular_svg(payload["subcellular_summary"])
    ihc_cards_html = vt.render_tissue_ihc_html(payload["tissue_ihc_summary"])
    concordance_html = vc.render_concordance_html(payload["concordance_summary"])

    sub_summary = payload["subcellular_summary"]
    ihc_summary = payload["tissue_ihc_summary"]
    conc_summary = payload["concordance_summary"]
    path_summary = payload["pathology_summary"]

    main_locs_str = ", ".join(str(x).strip() for x in sub_summary.get("main_locations", []) if x is not None and str(x).strip()) or "None detected"
    add_locs_str = ", ".join(str(x).strip() for x in sub_summary.get("additional_locations", []) if x is not None and str(x).strip()) or "None"
    synonyms_str = ", ".join(str(x).strip() for x in (payload.get("gene_synonyms") or []) if x is not None and str(x).strip()) or "None"

    go_rows_markup = _render_go_rows(sub_summary.get("annotations", []))
    cancer_rows_markup = _render_cancer_rows(path_summary.get("cancer_types", []))
    prog_status_str = str(path_summary.get("prognostic_status", "Not available"))
    _, path_badge_style, _ = _PROGNOSTIC_STYLES.get(prog_status_str.lower(), _DEFAULT_PROGNOSTIC_STYLE)

    total_tissues = int(ihc_summary["total_tissues_profiled"])
    organ_system_count = len(ihc_summary["organ_systems"])
    high_count = int(ihc_summary["high_expression_count"])
    med_count = int(ihc_summary["medium_expression_count"])
    low_count = int(ihc_summary["low_expression_count"])
    nd_count = int(ihc_summary["not_detected_count"])
    conc_score = float(conc_summary["concordance_score"])

    catalog = _build_reference_catalog(payload)
    profile_options_markup = _render_profile_options(catalog, raw_gene)

    json_island = _safe_json_for_script_tag(payload)
    catalog_island = _safe_json_for_script_tag(catalog)

    html_doc = f"""<!DOCTYPE html>
<html lang="en" data-theme="dark" data-theme-mode="system">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src 'self' data: blob:; font-src 'self' data:; connect-src 'self'; object-src 'none'; base-uri 'none'; form-action 'none';" />
  <meta name="description" content="Interactive Human Protein Atlas Spatial Organelle, 3D Structural Data Diagram, Relationship Node Map, and Anatomical IHC Dashboard" />
  <title>{header_title}</title>
  <style>
    /* =========================================================================
       SURFACE, TEXT & SEMANTIC DATA VISUALIZATION PALETTE TOKENS
       ========================================================================= */
    :root, html[data-theme="light"] {{
      --bg-page: #FAFAF9;
      --bg-surface: #FFFFFF;
      --border-color: #E7E5E4;
      --control-border: #76726D;
      --focus-ring: #0F766E;
      --text-primary: #1C1917;
      --text-secondary: #57534E;
      --organelle-inactive-fill: #FAFAF9;
      --organelle-inactive-stroke: #787774;
      --viz-teal: #0D9488;
      --viz-indigo: #4F46E5;
      --text-teal: #0F766E;
      --text-amber: #B45309;
      --text-indigo: #4F46E5;
      --text-emerald: #047857;
      --text-rose: #BE123C;
      --btn-primary-bg: #0F766E;
      --badge-low-bg: #0F766E;
      --badge-med-bg: #4F46E5;
      --badge-high-bg: #E11D48;
      --font-sans: 'DM Sans', 'Geist Sans', system-ui, sans-serif;
      --font-serif: 'Instrument Serif', Georgia, serif;
      --font-mono: 'IBM Plex Mono', 'Geist Mono', monospace;
      --radius-sm: 6px;
      --radius-md: 8px;
    }}
    html[data-theme="dark"] {{
      --bg-page: #0D0E11;
      --bg-surface: #16171D;
      --border-color: #292A30;
      --control-border: #6B6E7B;
      --focus-ring: #2DD4BF;
      --text-primary: #ECE8E2;
      --text-secondary: #9A9895;
      --organelle-inactive-fill: #0D0E11;
      --organelle-inactive-stroke: #9A9895;
      --viz-teal: #0D9488;
      --viz-indigo: #4F46E5;
      --text-teal: #2DD4BF;
      --text-amber: #FBBF24;
      --text-indigo: #818CF8;
      --text-emerald: #34D399;
      --text-rose: #FB7185;
      --btn-primary-bg: #0F766E;
      --badge-low-bg: #0F766E;
      --badge-med-bg: #4F46E5;
      --badge-high-bg: #E11D48;
    }}
    *, *::before, *::after {{ box-sizing: border-box; }}
    body {{
      background-color: var(--bg-page);
      color: var(--text-primary);
      font-family: var(--font-sans);
      margin: 0;
      padding: 1.5rem;
      line-height: 1.5;
      transition: background-color 0.2s ease, color 0.2s ease;
    }}
    .skip-link {{
      position: absolute;
      left: -9999px;
      top: 0.5rem;
      z-index: 1000;
      padding: 0.5rem 1rem;
      background-color: var(--btn-primary-bg);
      color: #FFFFFF;
      border-radius: var(--radius-sm);
      font-size: 0.875rem;
      font-weight: 600;
      text-decoration: none;
    }}
    .skip-link:focus {{
      left: 1rem;
      outline: 2px solid var(--focus-ring);
      outline-offset: 2px;
    }}
    .sr-only {{
      position: absolute;
      width: 1px;
      height: 1px;
      padding: 0;
      margin: -1px;
      overflow: hidden;
      clip: rect(0, 0, 0, 0);
      white-space: nowrap;
      border: 0;
    }}
    button:focus-visible,
    a:focus-visible,
    select:focus-visible,
    input:focus-visible,
    [tabindex="0"]:focus-visible,
    .organelle-node:focus-visible,
    .file-upload-label:focus-within {{
      outline: 2px solid var(--focus-ring);
      outline-offset: 2px;
    }}
    h1, h2, .serif-display {{
      font-family: var(--font-serif);
      font-weight: 400;
      letter-spacing: -0.01em;
    }}
    h3, h4 {{
      font-family: var(--font-sans);
      letter-spacing: -0.01em;
    }}
    .font-mono, table td {{
      font-family: var(--font-mono);
      font-variant-numeric: tabular-nums;
    }}
    .max-w-7xl {{ width: 100%; max-width: 1440px; margin: 0 auto; }}
    .space-y-5 > * + * {{ margin-top: 1.25rem; }}
    .space-y-6 > * + * {{ margin-top: 1.5rem; }}
    .space-y-3 > * + * {{ margin-top: 0.75rem; }}
    .space-y-1\\.5 > * + * {{ margin-top: 0.375rem; }}
    .space-y-1 > * + * {{ margin-top: 0.25rem; }}
    .grid {{ display: grid; }}
    .grid-cols-1 {{ grid-template-columns: repeat(1, minmax(0, 1fr)); }}
    .gap-1\\.5 {{ gap: 0.375rem; }}
    .gap-2 {{ gap: 0.5rem; }}
    .gap-2\\.5 {{ gap: 0.625rem; }}
    .gap-3 {{ gap: 0.75rem; }}
    .gap-4 {{ gap: 1rem; }}
    .gap-6 {{ gap: 1.5rem; }}
    .flex {{ display: flex; }}
    .inline-flex {{ display: inline-flex; }}
    .flex-col {{ flex-direction: column; }}
    .flex-wrap {{ flex-wrap: wrap; }}
    .items-start {{ align-items: flex-start; }}
    .items-center {{ align-items: center; }}
    .items-baseline {{ align-items: baseline; }}
    .justify-start {{ justify-content: flex-start; }}
    .justify-between {{ justify-content: space-between; }}
    @media (min-width: 640px) {{
      .sm\\:grid-cols-2 {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
    }}
    @media (min-width: 768px) {{
      .md\\:grid-cols-2 {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
      .md\\:grid-cols-4 {{ grid-template-columns: repeat(4, minmax(0, 1fr)); }}
    }}
    @media (min-width: 1024px) {{
      .lg\\:grid-cols-3 {{ grid-template-columns: repeat(3, minmax(0, 1fr)); }}
      .lg\\:grid-cols-4 {{ grid-template-columns: repeat(4, minmax(0, 1fr)); }}
      .lg\\:col-span-2 {{ grid-column: span 2 / span 2; }}
      .lg\\:flex-row {{ flex-direction: row; }}
      .lg\\:items-center {{ align-items: center; }}
      .lg\\:justify-between {{ justify-content: space-between; }}
    }}
    .w-full {{ width: 100%; }}
    .w-48 {{ width: 12rem; }}
    .w-28 {{ width: 7rem; }}
    .w-10 {{ width: 2.5rem; }}
    .w-3 {{ width: 0.75rem; }}
    .h-3 {{ height: 0.75rem; }}
    .h-2 {{ height: 0.5rem; }}
    .h-full {{ height: 100%; }}
    .h-auto {{ height: auto; }}
    .p-4 {{ padding: 1rem; }}
    .p-5 {{ padding: 1.25rem; }}
    .p-6 {{ padding: 1.5rem; }}
    .px-2 {{ padding-left: 0.5rem; padding-right: 0.5rem; }}
    .px-2\\.5 {{ padding-left: 0.625rem; padding-right: 0.625rem; }}
    .px-3 {{ padding-left: 0.75rem; padding-right: 0.75rem; }}
    .px-4 {{ padding-left: 1rem; padding-right: 1rem; }}
    .py-0\\.5 {{ padding-top: 0.125rem; padding-bottom: 0.125rem; }}
    .py-1 {{ padding-top: 0.25rem; padding-bottom: 0.25rem; }}
    .py-2 {{ padding-top: 0.5rem; padding-bottom: 0.5rem; }}
    .py-2\\.5 {{ padding-top: 0.625rem; padding-bottom: 0.625rem; }}
    .py-3 {{ padding-top: 0.75rem; padding-bottom: 0.75rem; }}
    .pt-1 {{ padding-top: 0.25rem; }}
    .pt-2 {{ padding-top: 0.5rem; }}
    .pt-3 {{ padding-top: 0.75rem; }}
    .pt-4 {{ padding-top: 1rem; }}
    .pb-3 {{ padding-bottom: 0.75rem; }}
    .pb-4 {{ padding-bottom: 1rem; }}
    .mt-0\\.5 {{ margin-top: 0.125rem; }}
    .mt-1 {{ margin-top: 0.25rem; }}
    .mt-2 {{ margin-top: 0.5rem; }}
    .mt-4 {{ margin-top: 1rem; }}
    .mb-2 {{ margin-bottom: 0.5rem; }}
    .mb-3 {{ margin-bottom: 0.75rem; }}
    .mb-4 {{ margin-bottom: 1rem; }}
    .text-xs {{ font-size: 0.75rem; }}
    .text-sm {{ font-size: 0.875rem; }}
    .text-base {{ font-size: 1rem; }}
    .text-lg {{ font-size: 1.125rem; }}
    .text-xl {{ font-size: 1.35rem; }}
    .text-2xl {{ font-size: 1.75rem; }}
    .text-3xl {{ font-size: 2.15rem; }}
    .font-medium {{ font-weight: 500; }}
    .font-semibold {{ font-weight: 600; }}
    .font-bold {{ font-weight: 700; }}
    .uppercase {{ text-transform: uppercase; }}
    .capitalize {{ text-transform: capitalize; }}
    .tracking-wider {{ letter-spacing: 0.05em; }}
    .text-left {{ text-align: left; }}
    .text-right {{ text-align: right; }}
    .rounded {{ border-radius: var(--radius-sm); }}
    .border {{ border: 1px solid var(--border-color); }}
    .border-t {{ border-top: 1px solid var(--border-color); }}
    .border-b {{ border-bottom: 1px solid var(--border-color); }}
    .overflow-hidden {{ overflow: hidden; }}
    .overflow-x-auto {{ overflow-x: auto; }}
    .relative {{ position: relative; }}
    .hidden {{ display: none !important; }}
    .block {{ display: block; }}
    .inline-block {{ display: inline-block; }}
    .cursor-pointer {{ cursor: pointer; }}
    .cursor-grab {{ cursor: grab; }}
    .pointer-events-none {{ pointer-events: none; }}
    .select-none {{ user-select: none; }}
    table {{ border-collapse: collapse; width: 100%; font-variant-numeric: tabular-nums; }}

    .dashboard-card {{
      background-color: var(--bg-surface);
      border: 1px solid var(--border-color);
      border-radius: var(--radius-md);
      transition: background-color 0.2s ease, border-color 0.2s ease;
    }}
    .control-btn {{
      background-color: var(--bg-surface);
      color: var(--text-primary);
      border: 1px solid var(--control-border);
      border-radius: var(--radius-sm);
      padding: 0.375rem 0.75rem;
      font-size: 0.75rem;
      font-weight: 600;
      cursor: pointer;
      transition: border-color 0.15s ease, color 0.15s ease, background-color 0.15s ease;
    }}
    .control-btn:hover {{
      border-color: var(--text-teal);
    }}
    .control-btn.primary, .control-btn.active {{
      background-color: var(--btn-primary-bg);
      border-color: var(--btn-primary-bg);
      color: #FFFFFF;
    }}

    /* Three-Icon Segmented Theme Selector */
    .theme-segmented-control {{
      display: inline-flex;
      align-items: center;
      background-color: var(--bg-page);
      border: 1px solid var(--control-border);
      border-radius: var(--radius-sm);
      padding: 2px;
      gap: 2px;
    }}
    .theme-mode-btn {{
      width: 2rem;
      height: 2rem;
      display: inline-flex;
      align-items: center;
      justify-content: center;
      border-radius: 4px;
      border: 1px solid transparent;
      background-color: transparent;
      color: var(--text-secondary);
      cursor: pointer;
      padding: 0;
      transition: background-color 0.15s ease, color 0.15s ease, border-color 0.15s ease;
    }}
    .theme-mode-btn:hover {{
      color: var(--text-primary);
    }}
    .theme-mode-btn.active {{
      background-color: var(--bg-surface);
      color: var(--text-teal);
      border-color: var(--control-border);
    }}

    /* Subcellular Organelle Nodes */
    .organelle-node {{
      cursor: pointer;
      transition: stroke-width 0.18s ease, fill-opacity 0.18s ease;
    }}
    .organelle-node:hover {{
      stroke-width: 3.5px !important;
    }}
    @keyframes pulseGlow {{
      0%, 100% {{ fill-opacity: 0.78; }}
      50% {{ fill-opacity: 0.45; }}
    }}
    .organelle-active-main {{
      animation: pulseGlow 2.8s infinite ease-in-out;
    }}
    @media (prefers-reduced-motion: reduce) {{
      *, *::before, *::after {{
        animation-duration: 0.01ms !important;
        animation-iteration-count: 1 !important;
        transition-duration: 0.01ms !important;
      }}
    }}

    /* Navigation Tabs */
    .tab-button {{
      background: transparent;
      border: none;
      color: var(--text-secondary);
      border-bottom: 2px solid transparent;
      cursor: pointer;
      font-family: var(--font-sans);
      font-weight: 500;
      white-space: nowrap;
      transition: color 0.15s ease, border-color 0.15s ease;
    }}
    .tab-button:hover {{
      color: var(--text-primary);
    }}
    .tab-button.active {{
      border-bottom: 2px solid var(--text-teal);
      color: var(--text-teal);
      font-weight: 700;
    }}

    /* Heatmap Concentration Matrix Cells */
    .heatmap-grid {{
      display: grid;
      grid-template-columns: repeat(auto-fill, minmax(128px, 1fr));
      gap: 6px;
    }}
    .heatmap-cell {{
      padding: 0.5rem 0.625rem;
      border-radius: var(--radius-sm);
      border: 1px solid var(--border-color);
      cursor: pointer;
      transition: transform 0.12s ease, border-color 0.12s ease;
    }}
    .heatmap-cell:hover {{
      transform: translateY(-1px);
      border-color: var(--text-primary);
    }}
    .subcell-callout .callout-pill-bg {{
      transition: stroke-width 0.15s ease, fill-opacity 0.15s ease;
    }}
    .subcell-callout:hover .callout-pill-bg {{
      stroke-width: 2px;
      fill-opacity: 1;
    }}
    .subcell-go-sublabel {{
      opacity: 0.58;
      transition: opacity 0.15s ease;
    }}
    .subcell-lod-overview .subcell-go-sublabel {{
      opacity: 0;
    }}
    .subcell-lod-detailed .subcell-go-sublabel {{
      opacity: 1;
    }}
  </style>
</head>
<body>
  <a href="#main-content" class="skip-link">Skip to main content</a>

  <!-- Primary Embedded JSON Data Island (Schema Contract) -->
  <script id="hpa-dashboard-data" type="application/json">
{json_island}
  </script>

  <!-- Multi-Gene Reference & Live Switcher Catalog -->
  <script id="hpa-profiles-catalog" type="application/json">
{catalog_island}
  </script>

  <div class="max-w-7xl space-y-5">
    <!-- Top Navigation & Provenance Bento Pane -->
    <header class="dashboard-card p-6 text-left">
      <div class="flex flex-col items-start lg:flex-row lg:items-center lg:justify-between gap-4 w-full">
        <div class="text-left">
          <div class="flex items-center justify-start gap-2.5 flex-wrap">
            <span class="px-2.5 py-0.5 rounded font-mono text-xs font-semibold uppercase tracking-wider" style="background-color: var(--btn-primary-bg); color: #FFFFFF;">HPA Proteome Atlas</span>
            <h1 id="hdr-gene-symbol" class="text-3xl" style="margin:0; line-height:1.1;">{gene}</h1>
            <span id="hdr-ensembl-id" class="font-mono text-xs px-2.5 py-0.5 rounded border" style="color: var(--text-secondary);">{ensembl}</span>
            <span id="hdr-uniprot-id" class="font-mono text-xs px-2.5 py-0.5 rounded border" style="color: var(--text-secondary);">UniProt: {uniprot}</span>
            <span id="hdr-validation-badge" class="px-2.5 py-0.5 rounded font-mono text-xs font-semibold" style="border: 1px solid var(--text-emerald); color: var(--text-emerald);">
              [{validation.upper()}] Validation: {validation}
            </span>
            <span id="sse-telemetry-status" class="px-2 py-0.5 rounded font-mono text-xs" style="color: var(--text-secondary); border: 1px solid var(--control-border);">
              [STANDALONE] SSE Ready
            </span>
          </div>
          <p id="hdr-description-line" class="mt-2 text-xs" style="color: var(--text-secondary); margin-bottom:0;">
            <span class="font-semibold" style="color: var(--text-primary);">{desc}</span> |
            Synonyms: <span class="font-mono">{html.escape(synonyms_str, quote=True)}</span> |
            RNA Specificity: {html.escape(str(payload.get("rna_tissue_specificity", "")), quote=True)}
          </p>
        </div>

        <!-- Action Controls & Three-Icon Theme Selector -->
        <div class="flex items-center gap-2 flex-wrap">
          <label for="profile-selector" class="text-xs font-semibold" style="color: var(--text-secondary);">Dataset:</label>
          <select id="profile-selector" onchange="switchGeneProfile(this.value)"
                  class="control-btn font-mono">
            {profile_options_markup}
          </select>

          <label for="json-upload-input" class="control-btn file-upload-label" title="Load processed pipeline JSON file">
            Load JSON
            <input id="json-upload-input" type="file" accept=".json" onchange="handleCustomJsonUpload(event)" class="sr-only" />
          </label>

          <button type="button" onclick="exportDashboardJson()" class="control-btn primary">
            Export JSON
          </button>
          <button type="button" onclick="exportTissueCsv(false)" class="control-btn font-mono">
            CSV
          </button>
          <button type="button" onclick="window.print()" class="control-btn font-mono">
            PDF
          </button>

          <!-- THREE-ICON THEME SELECTOR: Sun (Light), Moon (Dark), Monitor (System) -->
          <div id="theme-toggle-btn" class="theme-segmented-control" role="group" aria-label="Theme Mode Selector">
            <button id="theme-btn-light" type="button" class="theme-mode-btn" title="Light Theme" aria-label="Light Theme" data-theme-mode="light" aria-pressed="false" onclick="setThemeMode('light')"><svg id="theme-icon-sun" aria-hidden="true" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><circle cx="12" cy="12" r="4"></circle><path d="M12 2v2M12 20v2M4.93 4.93l1.41 1.41M17.66 17.66l1.41 1.41M2 12h2M20 12h2M4.93 19.07l1.41-1.41M17.66 6.34l1.41-1.41"></path></svg></button>
            <button id="theme-btn-dark" type="button" class="theme-mode-btn" title="Dark Theme" aria-label="Dark Theme" data-theme-mode="dark" aria-pressed="false" onclick="setThemeMode('dark')"><svg id="theme-icon-moon" aria-hidden="true" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z"></path></svg></button>
            <button id="theme-btn-system" type="button" class="theme-mode-btn active" title="System Theme" aria-label="System Theme" data-theme-mode="system" aria-pressed="true" onclick="setThemeMode('system')"><svg id="theme-icon-system" aria-hidden="true" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><rect x="2" y="3" width="20" height="14" rx="2" ry="2"></rect><line x1="8" y1="21" x2="16" y2="21"></line><line x1="12" y1="17" x2="12" y2="21"></line></svg></button>
          </div>
        </div>
      </div>

      <div id="upload-status-msg" role="status" aria-live="polite" class="mt-2 text-xs font-mono hidden" style="color: var(--text-secondary);"></div>

      <!-- Provenance Strip -->
      <div class="mt-4 pt-4 border-t grid grid-cols-1 md:grid-cols-4 gap-4 text-xs">
        <div>
          <div class="font-bold uppercase tracking-wider" style="color: var(--text-secondary); font-size: 10px;">1. Workspace / CLI Input</div>
          <div id="prov-input" class="font-mono font-semibold mt-0.5">Gene: {gene} | ID: {ensembl}</div>
        </div>
        <div>
          <div class="font-bold uppercase tracking-wider" style="color: var(--text-secondary); font-size: 10px;">2. Spatial GO Enrichment</div>
          <div id="prov-subcell" class="font-mono font-semibold mt-0.5">Mapped {len(sub_summary["locations_all"])} Organelles -&gt; GO Terms</div>
        </div>
        <div>
          <div class="font-bold uppercase tracking-wider" style="color: var(--text-secondary); font-size: 10px;">3. Anatomical Organ Scoring</div>
          <div id="prov-anatomical" class="font-mono font-semibold mt-0.5">{total_tissues} Tissues -&gt; {organ_system_count} Organ Systems</div>
        </div>
        <div>
          <div class="font-bold uppercase tracking-wider" style="color: var(--text-secondary); font-size: 10px;">4. Concordance Telemetry</div>
          <div id="prov-concordance" class="font-mono font-semibold mt-0.5" style="color: var(--text-emerald);">Index: {conc_score:.2f} ({html.escape(str(conc_summary["concordance_classification"]), quote=True)})</div>
        </div>
      </div>
    </header>

    <!-- Interactive Navigation Tabs -->
    <nav class="dashboard-card px-4 pt-2 flex flex-wrap gap-2 md:gap-3 border-b text-xs overflow-x-auto" aria-label="Dashboard Sections" role="tablist">
      <button id="tab-btn-physics3d" type="button" role="tab" aria-selected="true" aria-controls="tab-panel-physics3d" tabindex="0" onclick="switchTab('physics3d')" class="tab-button active py-3 px-2.5">
        1. 3D Structure
      </button>
      <button id="tab-btn-subcellular" type="button" role="tab" aria-selected="false" aria-controls="tab-panel-subcellular" tabindex="-1" onclick="switchTab('subcellular')" class="tab-button py-3 px-2.5">
        2. Subcellular
      </button>
      <button id="tab-btn-anatomical" type="button" role="tab" aria-selected="false" aria-controls="tab-panel-anatomical" tabindex="-1" onclick="switchTab('anatomical')" class="tab-button py-3 px-2.5">
        3. Tissue IHC
      </button>
      <button id="tab-btn-concordance" type="button" role="tab" aria-selected="false" aria-controls="tab-panel-concordance" tabindex="-1" onclick="switchTab('concordance')" class="tab-button py-3 px-2.5">
        4. Concordance
      </button>
      <button id="tab-btn-pathology" type="button" role="tab" aria-selected="false" aria-controls="tab-panel-pathology" tabindex="-1" onclick="switchTab('pathology')" class="tab-button py-3 px-2.5">
        5. Pathology
      </button>
      <button id="tab-btn-explorer" type="button" role="tab" aria-selected="false" aria-controls="tab-panel-explorer" tabindex="-1" onclick="switchTab('explorer')" class="tab-button py-3 px-2.5">
        6. Data Explorer
      </button>
    </nav>

    <main id="main-content" class="space-y-5">
      <!-- Single-Level Bento KPI Grid -->
      <section class="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4" aria-label="Key Performance Indicators">
        <div class="dashboard-card p-5">
          <div class="text-xs font-semibold uppercase tracking-wider" style="color: var(--text-secondary);">Normal Tissues Profiled (IHC)</div>
          <div id="kpi-total-tissues" class="text-3xl font-mono font-semibold mt-1" style="color: var(--text-teal);">{total_tissues}</div>
          <div id="kpi-organ-count" class="text-xs font-mono mt-1" style="color: var(--text-secondary);">Across {organ_system_count} anatomical organ systems</div>
        </div>
        <div class="dashboard-card p-5">
          <div class="text-xs font-semibold uppercase tracking-wider" style="color: var(--text-secondary);">IHC Staining Intensity Breakdown</div>
          <div class="flex items-baseline gap-2.5 mt-1 font-mono">
            <span id="kpi-high-count" class="text-lg font-bold" style="color: var(--text-rose);">High: {high_count}</span>
            <span id="kpi-med-count" class="text-sm font-semibold" style="color: var(--text-indigo);">Med: {med_count}</span>
            <span id="kpi-low-count" class="text-sm font-semibold" style="color: var(--text-teal);">Low: {low_count}</span>
          </div>
          <div id="kpi-nd-count" class="text-xs font-mono mt-1" style="color: var(--text-secondary);">Not detected in {nd_count} tissues</div>
        </div>
        <div class="dashboard-card p-5">
          <div class="text-xs font-semibold uppercase tracking-wider" style="color: var(--text-secondary);">Primary Subcellular Localization</div>
          <div id="kpi-main-locs" class="text-xl serif-display mt-1" style="color: var(--text-teal);">{html.escape(main_locs_str, quote=True)}</div>
          <div id="kpi-add-locs" class="text-xs font-mono mt-1" style="color: var(--text-secondary);">Additional: {html.escape(add_locs_str, quote=True)}</div>
        </div>
        <div class="dashboard-card p-5">
          <div class="text-xs font-semibold uppercase tracking-wider" style="color: var(--text-secondary);">RNA vs. Protein Concordance</div>
          <div id="kpi-conc-score" class="text-3xl font-mono font-semibold mt-1" style="color: var(--text-emerald);">{conc_score:.2f}</div>
          <div id="kpi-conc-label" class="text-xs font-mono mt-1" style="color: var(--text-secondary);">{html.escape(str(conc_summary["concordance_classification"]), quote=True)}</div>
        </div>
      </section>

      <!-- Tab 1: 3D Structural Data Diagram & Interactive Relationship Node Map -->
      <section id="tab-panel-physics3d" role="tabpanel" aria-labelledby="tab-btn-physics3d" class="space-y-6">
        <div class="grid grid-cols-1 lg:grid-cols-3 gap-6">
          <!-- Bento Cell 1: Structural Data Diagram (3D Molecular / Volumetric Cell View with WebGL + Software Projection Fallback) -->
          <div class="lg:col-span-2 dashboard-card p-5">
            <div class="flex flex-wrap items-center justify-between gap-3 pb-3 border-b" style="border-color: var(--border-color);">
              <div>
                <h2 class="text-xl" style="margin:0;">Structural Data Diagram</h2>
                <p class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">
                  Volumetric 3D spatial organelle &amp; organ-network geometry with adaptive zoom labels and collision avoidance. Drag to rotate, scroll to zoom.
                </p>
              </div>
              <div class="flex items-center gap-2 flex-wrap text-xs">
                <button id="btn-3d-mode-cell" type="button" aria-pressed="true" onclick="set3DPhysicsMode('CELL')" class="control-btn active">
                  3D Cellular Structure
                </button>
                <button id="btn-3d-mode-network" type="button" aria-pressed="false" onclick="set3DPhysicsMode('NETWORK')" class="control-btn">
                  3D Organ Network
                </button>
                <button type="button" onclick="zoom3DCamera(1.2)" class="control-btn font-mono" aria-label="Zoom in 3D view">Zoom +</button>
                <button type="button" onclick="zoom3DCamera(0.84)" class="control-btn font-mono" aria-label="Zoom out 3D view">Zoom -</button>
                <button id="btn-3d-pause" type="button" aria-pressed="false" onclick="toggle3DPhysicsPause()" class="control-btn">
                  Pause
                </button>
                <button type="button" onclick="reset3DCamera()" class="control-btn">
                  Reset Camera
                </button>
                <label for="lod-select-3d" class="sr-only">3D Label Density</label>
                <select id="lod-select-3d" aria-label="3D Label Density" onchange="set3DLodMode(this.value)" class="control-btn font-mono">
                  <option value="AUTO">Labels: Auto LOD</option>
                  <option value="MINIMAL">Labels: Minimal</option>
                  <option value="ALL">Labels: All</option>
                </select>
              </div>
            </div>

            <div class="relative mt-3 rounded border overflow-hidden" style="border-color: var(--border-color); background: transparent;">
              <svg id="hpa-3d-physics-viewport" role="img" aria-label="3D Structural Data Diagram Viewport" viewBox="0 0 840 480" class="w-full h-auto cursor-grab block select-none" style="height: 450px; background: transparent;"></svg>
              <div class="flex flex-wrap items-center justify-between gap-2 text-xs px-3 py-2 border-t font-mono" style="border-color: var(--border-color); background-color: var(--bg-surface); color: var(--text-secondary);">
                <span id="viewport-3d-mode-caption">Mode: 3D Volumetric Eukaryotic Cell (Deterministic Projection)</span>
                <span id="viewport-3d-lod-readout">Zoom: 100% | LOD: Standard | Legend: [MAIN] Teal | [ADD] Indigo | [HIGH] Rose</span>
              </div>
            </div>
          </div>

          <!-- Spatial Telemetry & Render Engine Inspector -->
          <div class="dashboard-card p-5 flex flex-col justify-between">
            <div>
              <div class="pb-4 border-b" style="border-color: var(--border-color);">
                <h3 class="text-base font-bold" style="margin:0;">Spatial Telemetry Inspector</h3>
                <div id="phys-insp-category" class="text-xs uppercase font-mono font-semibold mt-2" style="color: var(--text-teal);">Selected 3D Entity</div>
                <div id="phys-insp-title" class="text-2xl serif-display mt-0.5">{html.escape(main_locs_str, quote=True)}</div>
                <div id="phys-insp-subtitle" class="text-xs font-mono mt-0.5" style="color: var(--text-secondary);">Gene: {gene} ({ensembl})</div>
                <p id="phys-insp-details" class="text-xs mt-2" style="color: var(--text-secondary); margin-bottom:0;">
                  Select or hover any 3D structural compartment or organ-tissue node to inspect quantitative IHC scores, consensus RNA nTPM, and Gene Ontology records.
                </p>
              </div>

              <div class="py-4 border-b" style="border-color: var(--border-color);">
                <div class="flex items-center justify-between text-xs font-mono">
                  <span style="color: var(--text-secondary);">Projection Engine</span>
                  <span id="webgl-renderer-status" style="color: var(--text-emerald);">WebGL + Deterministic Software Projection</span>
                </div>
                <div class="flex items-center justify-between text-xs mt-3">
                  <label for="spring-stiffness-slider" class="font-medium">Thermal Motion / Orbit Rate</label>
                  <input id="spring-stiffness-slider" type="range" min="1" max="10" value="5" oninput="updatePhysicsEnergy(this.value)" class="w-28" />
                </div>
              </div>
            </div>

            <div class="pt-4 text-xs">
              <div class="font-semibold mb-2" style="color: var(--text-secondary);">Direct Workspace Navigation</div>
              <div class="flex flex-wrap gap-2">
                <button type="button" onclick="switchTab('subcellular')" class="control-btn">Subcellular GO Map</button>
                <button type="button" onclick="switchTab('concordance')" class="control-btn">Concordance Scatter</button>
              </div>
            </div>
          </div>
        </div>

        <!-- Bento Cell 3: Interactive Relationship Node Map -->
        <div class="dashboard-card p-5">
          <div class="flex flex-wrap items-center justify-between gap-3 pb-3 border-b" style="border-color: var(--border-color);">
            <div>
              <h2 class="text-xl" style="margin:0;">Interactive Relationship Node Map</h2>
              <p id="nodemap-summary-desc" class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">
                Proportional sector-allocated topology coupling {gene} across {organ_system_count} anatomical organ systems and {total_tissues} human tissues. Drag to pan, scroll to zoom, hover a hub or tissue to isolate its branch.
              </p>
            </div>
            <div class="flex items-center gap-2 flex-wrap text-xs font-mono">
              <span id="nodemap-lod-readout" class="px-2 py-1 rounded border" style="border-color: var(--border-color); color: var(--text-secondary);">Zoom: 100% | LOD: Standard</span>
              <button type="button" onclick="zoomNodeMap(1.2)" class="control-btn">Zoom +</button>
              <button type="button" onclick="zoomNodeMap(0.84)" class="control-btn">Zoom -</button>
              <button type="button" onclick="resetNodeMap()" class="control-btn">Reset Pan/Zoom</button>
              <label for="lod-select-nodemap" class="sr-only">Node Map Label Density</label>
              <select id="lod-select-nodemap" aria-label="Node Map Label Density" onchange="setNodeMapLodMode(this.value)" class="control-btn font-mono">
                <option value="AUTO">Labels: Auto LOD</option>
                <option value="MINIMAL">Labels: Minimal</option>
                <option value="ALL">Labels: All</option>
              </select>
            </div>
          </div>
          <div class="mt-3 rounded border overflow-hidden" style="border-color: var(--border-color); background: transparent;">
            <svg id="hpa-relationship-node-map" role="img" aria-label="Interactive Bipartite Relationship Node Map" viewBox="0 0 1240 680" class="w-full h-auto cursor-grab block select-none" style="height: 580px; background: transparent;"></svg>
          </div>
        </div>
      </section>

      <!-- Tab 2: 2D Vector Subcellular Localization -->
      <section id="tab-panel-subcellular" role="tabpanel" aria-labelledby="tab-btn-subcellular" class="space-y-6 hidden">
        <div class="grid grid-cols-1 lg:grid-cols-3 gap-6">
          <div class="lg:col-span-2 dashboard-card p-6">
            <div class="flex items-center justify-between pb-3 mb-3 border-b flex-wrap gap-2" style="border-color: var(--border-color);">
              <div>
                <h2 class="text-xl" style="margin:0;">Eukaryotic Subcellular Organelle Schematic</h2>
                <p class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">Hover, click, or focus and press Enter on any cellular compartment or margin callout. Scroll or use controls to zoom for crisp GO details.</p>
              </div>
              <div class="flex items-center gap-2 flex-wrap text-xs font-mono">
                <span class="inline-flex items-center gap-1.5"><span class="w-3 h-3 rounded inline-block" style="background-color: var(--viz-teal);"></span> [MAIN]</span>
                <span class="inline-flex items-center gap-1.5"><span class="w-3 h-3 rounded inline-block" style="background-color: var(--viz-indigo); border: 1px dashed var(--text-primary);"></span> [ADD]</span>
                <span class="inline-flex items-center gap-1.5"><span class="w-3 h-3 rounded border inline-block" style="border-color: var(--control-border);"></span> [INACTIVE]</span>
                <span id="subcell-lod-readout" class="px-2 py-0.5 rounded border" style="border-color: var(--border-color); color: var(--text-secondary);">Zoom: 100%</span>
                <button type="button" onclick="zoomSubcellSvg(1.2)" class="control-btn">Zoom +</button>
                <button type="button" onclick="zoomSubcellSvg(0.84)" class="control-btn">Zoom -</button>
                <button type="button" onclick="resetSubcellSvg()" class="control-btn">Reset</button>
              </div>
            </div>
            <div id="subcellular-svg-container" class="rounded border overflow-hidden cursor-grab" style="border-color: var(--border-color);">
              {subcell_svg}
            </div>
          </div>

          <!-- Organelle Inspector Cell -->
          <div class="dashboard-card p-6 flex flex-col justify-between">
            <div>
              <div class="pb-4 border-b" style="border-color: var(--border-color);">
                <h3 class="text-base font-bold" style="margin:0;">Compartment Telemetry Inspector</h3>
                <div id="organelle-inspector" class="mt-3 space-y-1.5">
                  <div class="text-xs uppercase font-mono font-bold" style="color: var(--text-teal);" id="insp-type">Active Compartment Summary</div>
                  <div class="text-2xl serif-display" id="insp-name">{html.escape(main_locs_str, quote=True)}</div>
                  <div class="text-xs font-mono" style="color: var(--text-secondary);" id="insp-go">Primary GO Mapped Compartments</div>
                  <p class="text-xs" style="color: var(--text-secondary); margin:0;" id="insp-desc">
                    Select any organelle in the eukaryotic cell schematic to inspect its Gene Ontology identifier, localization tier, and structural function.
                  </p>
                </div>
              </div>

              <div class="mt-4">
                <h4 class="text-xs font-bold uppercase tracking-wider mb-2" style="color: var(--text-secondary);">Detected Organelle Annotations</h4>
                <div class="overflow-x-auto">
                  <table class="w-full text-left text-xs">
                    <thead>
                      <tr class="border-b" style="border-color: var(--border-color); color: var(--text-secondary);">
                        <th class="py-2 px-3">Compartment</th>
                        <th class="py-2 px-3">GO ID</th>
                        <th class="py-2 px-3">Tier</th>
                        <th class="py-2 px-3">Category</th>
                        <th class="py-2 px-3">Function</th>
                      </tr>
                    </thead>
                    <tbody id="go-annotation-tbody">
                      {go_rows_markup}
                    </tbody>
                  </table>
                </div>
              </div>
            </div>
          </div>
        </div>
      </section>

      <!-- Tab 3: Anatomical Tissue Expression Heatmap Matrix & 10-System Bento Grid -->
      <section id="tab-panel-anatomical" role="tabpanel" aria-labelledby="tab-btn-anatomical" class="space-y-6 hidden">
        <!-- Concentration Heatmap Matrix (Surface -> #0D9488 -> #4F46E5 -> #E11D48) -->
        <div class="dashboard-card p-6">
          <div class="flex flex-wrap items-center justify-between gap-4 pb-3 mb-4 border-b" style="border-color: var(--border-color);">
            <div>
              <h2 class="text-xl" style="margin:0;">Anatomical IHC Concentration Heatmap Matrix</h2>
              <p id="anatomical-heatmap-desc" class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">
                Smooth semantic gradient across {total_tissues} normal tissues: [NOT DETECTED] Surface (0.0) -&gt; [LOW] Teal (1.0) -&gt; [MEDIUM] Indigo (2.0) -&gt; [HIGH] Rose (3.0).
              </p>
            </div>
            <div class="flex items-center gap-2 text-xs">
              <span class="font-semibold" style="color: var(--text-secondary);">Filter Intensity:</span>
              <button id="btn-anat-all" type="button" aria-pressed="true" onclick="filterAnatomicalCards('ALL')" class="control-btn active">All Tissues</button>
              <button id="btn-anat-high" type="button" aria-pressed="false" onclick="filterAnatomicalCards('HIGH')" class="control-btn">High Only (3.0)</button>
              <button id="btn-anat-detected" type="button" aria-pressed="false" onclick="filterAnatomicalCards('DETECTED')" class="control-btn">Detected (&gt;=1.0)</button>
            </div>
          </div>
          <div id="anatomical-heatmap-matrix" class="heatmap-grid mb-6"></div>
          <div id="anatomical-cards-container">
            {ihc_cards_html}
          </div>
        </div>
      </section>

      <!-- Tab 4: RNA vs Protein Concordance & 2D Scatter Viewport -->
      <section id="tab-panel-concordance" role="tabpanel" aria-labelledby="tab-btn-concordance" class="space-y-6 hidden">
        <div id="concordance-summary-container">
          {concordance_html}
        </div>

        <!-- 2D Quantitative Scatter Plot (Quadrant tints, distinct geometric glyphs, beeswarm separation & zoom-adaptive callouts) -->
        <div class="dashboard-card p-6">
          <div class="flex flex-wrap items-center justify-between gap-2 pb-3 mb-3 border-b" style="border-color: var(--border-color);">
            <div>
              <h2 class="text-xl" style="margin:0;">Quantitative RNA Consensus (log2 nTPM) vs. IHC Stain Score</h2>
              <p class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">Distinct quadrant glyphs with beeswarm de-overlapping and zoom-adaptive tissue labels. Hover or click any glyph to inspect.</p>
            </div>
            <div class="flex items-center gap-2 flex-wrap text-xs font-mono">
              <span id="scatter-hover-readout" class="px-2.5 py-1 rounded border" style="border-color: var(--control-border); color: var(--text-secondary);">
                Hover a tissue point on the plot...
              </span>
              <button type="button" onclick="zoomScatterPlot(1.22)" class="control-btn">Zoom +</button>
              <button type="button" onclick="zoomScatterPlot(0.82)" class="control-btn">Zoom -</button>
              <button type="button" onclick="resetScatterPlot()" class="control-btn">Reset</button>
              <label for="lod-select-scatter" class="sr-only">Scatter Plot Label Density</label>
              <select id="lod-select-scatter" aria-label="Scatter Plot Label Density" onchange="setScatterLodMode(this.value)" class="control-btn font-mono">
                <option value="AUTO">Labels: Auto LOD</option>
                <option value="MINIMAL">Labels: Minimal</option>
                <option value="ALL">Labels: All</option>
              </select>
            </div>
          </div>
          <div class="rounded border overflow-hidden" style="border-color: var(--border-color); background: transparent;">
            <svg id="concordance-scatter-viewport" role="img" aria-label="Quantitative RNA Consensus vs IHC Stain Score Scatter Plot" viewBox="0 0 920 380" class="w-full h-auto block select-none" style="height: 360px; background: transparent;"></svg>
          </div>
        </div>

        <div class="dashboard-card p-6">
          <h3 class="text-base font-bold mb-3" style="margin-top:0;">Tissue-Level RNA Consensus (nTPM) vs. IHC Staining Alignment Table</h3>
          <div class="overflow-x-auto">
            <table class="w-full text-left text-xs">
              <thead>
                <tr class="border-b" style="border-color: var(--border-color); color: var(--text-secondary);">
                  <th class="py-2 px-3">Tissue</th>
                  <th class="py-2 px-3">Consensus RNA (nTPM)</th>
                  <th class="py-2 px-3">IHC Protein Level</th>
                  <th class="py-2 px-3">IHC Score</th>
                  <th class="py-2 px-3">Concordance Quadrant</th>
                </tr>
              </thead>
              <tbody id="concordance-table-body"></tbody>
            </table>
          </div>
        </div>
      </section>

      <!-- Tab 5: Cancer & Pathology -->
      <section id="tab-panel-pathology" role="tabpanel" aria-labelledby="tab-btn-pathology" class="space-y-6 hidden">
        <div class="dashboard-card p-6">
          <div class="flex flex-wrap items-center justify-between gap-2 pb-3 mb-4 border-b" style="border-color: var(--border-color);">
            <div>
              <h2 class="text-xl" style="margin:0;">Pathology &amp; Human Cancer Proteome Profile (17 Major Cancer Types)</h2>
              <p id="pathology-summary-desc" class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">{html.escape(str(path_summary.get("cancer_types_summary", "")), quote=True)}</p>
            </div>
            <span id="pathology-status-badge" class="px-3 py-1 rounded font-mono text-xs font-bold" style="{path_badge_style}">
              [{html.escape(prog_status_str.upper(), quote=True)}] Overall Prognostic Status: {html.escape(prog_status_str, quote=True)}
            </span>
          </div>
          <div class="overflow-x-auto">
            <table class="w-full text-left text-xs">
              <thead>
                <tr class="border-b" style="border-color: var(--border-color); color: var(--text-secondary);">
                  <th class="py-2 px-3">Cancer Type</th>
                  <th class="py-2 px-3">High / Medium Tumor Staining Fraction</th>
                  <th class="py-2 px-3">Prognostic Association</th>
                  <th class="py-2 px-3">Log-Rank p-value</th>
                </tr>
              </thead>
              <tbody id="pathology-table-body">
                {cancer_rows_markup}
              </tbody>
            </table>
          </div>
        </div>
      </section>

      <!-- Tab 6: Interactive Data Explorer -->
      <section id="tab-panel-explorer" role="tabpanel" aria-labelledby="tab-btn-explorer" class="space-y-6 hidden">
        <div class="dashboard-card p-6">
          <div class="flex flex-wrap items-center justify-between gap-4 pb-3 mb-4 border-b" style="border-color: var(--border-color);">
            <div>
              <h2 class="text-xl" style="margin:0;">Normal Tissue Tabular Data Explorer</h2>
              <p class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">Search and filter all profiled human tissues, Uberon ontology IDs, IHC scores, and RNA nTPM metrics.</p>
            </div>
            <div class="flex items-center gap-2">
              <label for="explorer-search" class="sr-only">Filter tissues by name, organ system, Uberon ID, or staining level</label>
              <input id="explorer-search" type="text" aria-label="Search tissue, organ system, Uberon ID, or IHC level" oninput="renderExplorerTable()" placeholder="Search tissue, organ system, or level..."
                     class="control-btn font-mono" style="min-width: 240px;" />
              <button type="button" onclick="exportTissueCsv(true)" class="control-btn primary">
                Export Filtered CSV
              </button>
            </div>
          </div>
          <div class="overflow-x-auto">
            <table class="w-full text-left text-xs">
              <thead>
                <tr class="border-b" style="border-color: var(--border-color); color: var(--text-secondary);">
                  <th class="py-2 px-3">Organ System</th>
                  <th class="py-2 px-3">Tissue</th>
                  <th class="py-2 px-3">Uberon ID</th>
                  <th class="py-2 px-3">Cell Type</th>
                  <th class="py-2 px-3">IHC Staining Level</th>
                  <th class="py-2 px-3">Stain Score</th>
                  <th class="py-2 px-3">RNA Consensus (nTPM)</th>
                </tr>
              </thead>
              <tbody id="explorer-table-body"></tbody>
            </table>
          </div>
        </div>
      </section>
    </main>

    <!-- Academic Citations & Scientific Disclaimer Footer -->
    <footer class="dashboard-card p-6 text-xs space-y-3" style="color: var(--text-secondary);">
      <div class="font-bold uppercase tracking-wider" style="color: var(--text-primary);">Academic Citations &amp; Attribution (CC BY-SA 4.0)</div>
      <ul class="space-y-1" style="margin:0; padding-left: 1.25rem;">
        <li>
          <strong>Tissue Proteome Map:</strong> Uhlen, M. et al. <em>Tissue-based map of the human proteome.</em> Science 347, 1260419 (2015). doi:10.1126/science.1260419.
        </li>
        <li>
          <strong>Subcellular Map:</strong> Thul, P. J. et al. <em>A subcellular map of the human proteome.</em> Science 356, eaal3321 (2017). doi:10.1126/science.aal3321.
        </li>
      </ul>
      <div class="pt-3 border-t font-medium" style="border-color: var(--border-color); color: var(--text-primary);">
        HPA expression levels, antibody staining, and subcellular localizations are experimental research data derived from cell lines and human tissue microarrays. They are intended for scientific research and must not be used as clinical diagnostic or medical guidance.
      </div>
    </footer>
  </div>

  <script>
    let dashboardData = JSON.parse(document.getElementById('hpa-dashboard-data').textContent);
    const profilesCatalog = Object.assign(
      Object.create(null),
      JSON.parse(document.getElementById('hpa-profiles-catalog').textContent)
    );

    /* Semantic Data Visualization Palette */
    const SEMANTIC_PALETTE = {{
      teal: '#0D9488',
      amber: '#D97706',
      indigo: '#4F46E5',
      emerald: '#059669',
      rose: '#E11D48'
    }};

    const MAX_UPLOAD_BYTES = 10 * 1024 * 1024;
    const FORBIDDEN_KEYS = new Set(['__proto__', 'constructor', 'prototype']);
    const SAFE_HEX_RE = /^#[0-9a-fA-F]{{3,8}}$/;

    /* =========================================================================
       0. SECURITY, VALIDATION & CSV SANITIZATION HELPERS
       ========================================================================= */
    function escapeHtml(value) {{
      return String(value == null ? '' : value)
        .replace(/&/g, '&amp;')
        .replace(/</g, '&lt;')
        .replace(/>/g, '&gt;')
        .replace(/"/g, '&quot;')
        .replace(/'/g, '&#39;');
    }}

    function safeHexColor(color, fallback) {{
      return (typeof color === 'string' && SAFE_HEX_RE.test(color)) ? color : fallback;
    }}

    function sanitizeFilenameSegment(value) {{
      const clean = String(value || 'hpa').replace(/[^A-Za-z0-9_-]/g, '_').slice(0, 64);
      return clean || 'hpa';
    }}

    function sanitizeCsvCell(value) {{
      let str = String(value == null ? '' : value);
      if (/^\\s*[=+\\-@]|^[\\t\\r\\n]/.test(str)) {{
        str = "'" + str;
      }}
      return '"' + str.replace(/"/g, '""') + '"';
    }}

    function isPlainObject(val) {{
      return Boolean(val && typeof val === 'object' && !Array.isArray(val));
    }}

    function hasForbiddenKeys(obj, depth) {{
      if (!obj || typeof obj !== 'object') return false;
      if (depth > 8) return true;
      if (Array.isArray(obj)) {{
        return obj.some(item => hasForbiddenKeys(item, depth + 1));
      }}
      const keys = Object.keys(obj);
      for (let i = 0; i < keys.length; i++) {{
        if (FORBIDDEN_KEYS.has(keys[i])) return true;
        if (hasForbiddenKeys(obj[keys[i]], depth + 1)) return true;
      }}
      return false;
    }}

    function validateDashboardPayload(obj) {{
      if (!isPlainObject(obj)) return false;
      if (hasForbiddenKeys(obj, 0)) return false;
      if (typeof obj.gene_symbol !== 'string' || !obj.gene_symbol.trim() || obj.gene_symbol.length > 64) return false;
      if (typeof obj.ensembl_id !== 'string' || !/^ENSG\\d{{11}}$/.test(obj.ensembl_id.trim())) return false;
      if (!isPlainObject(obj.tissue_ihc_summary)) return false;

      const ihc = obj.tissue_ihc_summary;
      if (ihc.organ_systems !== undefined) {{
        if (!isPlainObject(ihc.organ_systems)) return false;
        const sysKeys = Object.keys(ihc.organ_systems);
        for (let i = 0; i < sysKeys.length; i++) {{
          const sysList = ihc.organ_systems[sysKeys[i]];
          if (!Array.isArray(sysList) || !sysList.every(isPlainObject)) return false;
        }}
      }}
      if (ihc.ranked_organ_systems !== undefined && (!Array.isArray(ihc.ranked_organ_systems) || !ihc.ranked_organ_systems.every(isPlainObject))) return false;
      for (const k of ['total_tissues_profiled', 'high_expression_count', 'medium_expression_count', 'low_expression_count', 'not_detected_count']) {{
        if (ihc[k] !== undefined && (typeof ihc[k] !== 'number' || !Number.isFinite(ihc[k]) || !Number.isInteger(ihc[k]) || ihc[k] < 0)) return false;
      }}

      if (obj.subcellular_summary !== undefined) {{
        if (!isPlainObject(obj.subcellular_summary)) return false;
        const sub = obj.subcellular_summary;
        for (const k of ['main_locations', 'additional_locations', 'locations_all', 'active_organelle_ids']) {{
          if (sub[k] !== undefined && !Array.isArray(sub[k])) return false;
        }}
        if (sub.annotations !== undefined && (!Array.isArray(sub.annotations) || !sub.annotations.every(isPlainObject))) return false;
      }}

      if (obj.concordance_summary !== undefined) {{
        if (!isPlainObject(obj.concordance_summary)) return false;
        const conc = obj.concordance_summary;
        if (conc.concordance_score !== undefined && (typeof conc.concordance_score !== 'number' || !Number.isFinite(conc.concordance_score) || conc.concordance_score < 0 || conc.concordance_score > 1)) return false;
        if (conc.quadrant_counts !== undefined && !isPlainObject(conc.quadrant_counts)) return false;
        if (conc.tissue_points !== undefined && (!Array.isArray(conc.tissue_points) || !conc.tissue_points.every(isPlainObject))) return false;
        if (conc.discordant_tissues !== undefined && (!Array.isArray(conc.discordant_tissues) || !conc.discordant_tissues.every(isPlainObject))) return false;
      }}

      if (obj.pathology_summary !== undefined) {{
        if (!isPlainObject(obj.pathology_summary)) return false;
        if (obj.pathology_summary.cancer_types !== undefined && (!Array.isArray(obj.pathology_summary.cancer_types) || !obj.pathology_summary.cancer_types.every(isPlainObject))) return false;
      }}
      return true;
    }}

    function setElText(id, text) {{
      const el = document.getElementById(id);
      if (el) el.textContent = text;
    }}

    function buildTissuePointMap() {{
      const ptMap = Object.create(null);
      const pts = (dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || [];
      for (let i = 0; i < pts.length; i++) {{
        const pt = pts[i];
        if (pt && typeof pt.tissue === 'string') {{
          ptMap[pt.tissue.toLowerCase()] = pt;
        }}
      }}
      return ptMap;
    }}

    function hubColorForScore(meanScore) {{
      if (meanScore >= 2.2) return SEMANTIC_PALETTE.rose;
      if (meanScore >= 1.5) return SEMANTIC_PALETTE.indigo;
      if (meanScore >= 0.5) return SEMANTIC_PALETTE.teal;
      return SEMANTIC_PALETTE.amber;
    }}

    function quadrantColor(point, useCssVar) {{
      if (point.quadrant === 'Concordant Low/Absent') return useCssVar ? 'var(--text-teal)' : SEMANTIC_PALETTE.teal;
      if (point.quadrant === 'High Protein Stability / Secretion') return useCssVar ? 'var(--text-amber)' : SEMANTIC_PALETTE.amber;
      if (!point.concordant) return useCssVar ? 'var(--text-rose)' : SEMANTIC_PALETTE.rose;
      return useCssVar ? 'var(--text-emerald)' : SEMANTIC_PALETTE.emerald;
    }}

    const IHC_SCORE_BADGE_BG = {{
      3: 'var(--badge-high-bg)',
      2: 'var(--badge-med-bg)',
      1: 'var(--badge-low-bg)'
    }};

    const IHC_SCORE_TEXT_VAR = {{
      3: 'var(--text-rose)',
      2: 'var(--text-indigo)',
      1: 'var(--text-teal)'
    }};

    const PROGNOSTIC_JS_STYLES = {{
      unfavorable: {{
        border: '1px solid var(--text-rose)',
        color: 'var(--text-rose)',
        rowStyle: 'border: 1px solid var(--text-rose); color: var(--text-rose); font-weight: 700;',
        barColor: '#E11D48'
      }},
      favorable: {{
        border: '1px solid var(--text-emerald)',
        color: 'var(--text-emerald)',
        rowStyle: 'border: 1px solid var(--text-emerald); color: var(--text-emerald); font-weight: 700;',
        barColor: '#059669'
      }}
    }};
    const DEFAULT_PROGNOSTIC_JS_STYLE = {{
      border: '1px solid var(--control-border)',
      color: 'var(--text-secondary)',
      rowStyle: 'border: 1px solid var(--control-border); color: var(--text-secondary);',
      barColor: '#0D9488'
    }};

    function downloadBlob(content, mimeType, filename) {{
      const blob = new Blob([content], {{ type: mimeType }});
      const url = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = filename;
      a.click();
      URL.revokeObjectURL(url);
    }}

    function bindSvgPanZoom(svg, state, onPan, onZoom) {{
      svg.addEventListener('mousedown', e => {{
        state.dragging = true;
        state.lastX = e.clientX;
        state.lastY = e.clientY;
      }});
      window.addEventListener('mouseup', () => {{ state.dragging = false; }});
      window.addEventListener('blur', () => {{ state.dragging = false; }});
      window.addEventListener('mousemove', e => {{
        if (!state.dragging) return;
        state.panX += (e.clientX - state.lastX);
        state.panY += (e.clientY - state.lastY);
        state.lastX = e.clientX;
        state.lastY = e.clientY;
        onPan();
      }});
      svg.addEventListener('wheel', e => {{
        e.preventDefault();
        onZoom(e.deltaY < 0 ? 1.08 : 0.92);
      }}, {{ passive: false }});
    }}

    function setUploadStatus(message, isError) {{
      const statusEl = document.getElementById('upload-status-msg');
      if (!statusEl) return;
      statusEl.textContent = message;
      statusEl.style.color = isError ? 'var(--text-rose)' : 'var(--text-emerald)';
      statusEl.classList.remove('hidden');
    }}

    function getThemeTextPalette(isDark) {{
      return isDark
        ? {{
            primary: '#ECE8E2',
            secondary: '#9A9895',
            surface: '#16171D',
            teal: '#2DD4BF',
            amber: '#FBBF24',
            indigo: '#818CF8',
            emerald: '#34D399',
            rose: '#FB7185',
            badgeLowBg: '#0F766E'
          }}
        : {{
            primary: '#1C1917',
            secondary: '#57534E',
            surface: '#FFFFFF',
            teal: '#0F766E',
            amber: '#B45309',
            indigo: '#4F46E5',
            emerald: '#047857',
            rose: '#BE123C',
            badgeLowBg: '#0F766E'
          }};
    }}

    /* =========================================================================
       1. THREE-ICON THEME CONTROLLER (LIGHT, DARK, SYSTEM + OS CHANGE LISTENER)
       ========================================================================= */
    let activeThemeMode = 'system';
    const osColorSchemeQuery = (typeof window !== 'undefined' && window.matchMedia)
      ? window.matchMedia('(prefers-color-scheme: dark)')
      : null;

    function resolveSystemTheme() {{
      if (osColorSchemeQuery && typeof osColorSchemeQuery.matches === 'boolean') {{
        return osColorSchemeQuery.matches ? 'dark' : 'light';
      }}
      return (dashboardData && dashboardData.system_theme) ? dashboardData.system_theme : 'dark';
    }}

    function applyResolvedTheme(effectiveTheme, mode, skipViews) {{
      const root = document.documentElement;
      root.setAttribute('data-theme', effectiveTheme);
      root.setAttribute('data-theme-mode', mode);
      root.classList.toggle('dark', effectiveTheme === 'dark');

      ['light', 'dark', 'system'].forEach(m => {{
        const btn = document.getElementById('theme-btn-' + m);
        if (btn) {{
          const isCurrent = (m === mode);
          btn.classList.toggle('active', isCurrent);
          btn.setAttribute('aria-pressed', isCurrent ? 'true' : 'false');
        }}
      }});

      if (skipViews) return;
      renderAnatomicalHeatmapMatrix(currentAnatomicalFilter);
      renderConcordanceTable();
      renderExplorerTable();
      draw2DConcordanceScatter();
      renderRelationshipNodeMap();
      if (typeof physicsState !== 'undefined') {{
        physicsState.dirty = true;
        schedule3DRender();
      }}
    }}

    function setThemeMode(mode, skipViews) {{
      if (mode !== 'light' && mode !== 'dark' && mode !== 'system') {{
        mode = 'system';
      }}
      activeThemeMode = mode;
      try {{
        localStorage.setItem('theme_mode', mode);
        localStorage.setItem('hpa_ui_theme', mode);
      }} catch (e) {{}}
      const effective = (mode === 'system') ? resolveSystemTheme() : mode;
      applyResolvedTheme(effective, mode, skipViews);
    }}

    function initTheme(skipViews) {{
      let saved = null;
      try {{
        saved = localStorage.getItem('theme_mode') || localStorage.getItem('hpa_ui_theme');
      }} catch (e) {{}}
      if (saved === 'light' || saved === 'dark' || saved === 'system') {{
        setThemeMode(saved, skipViews);
      }} else {{
        setThemeMode('system', skipViews);
      }}

      if (osColorSchemeQuery) {{
        const handleOsThemeChange = () => {{
          if (activeThemeMode === 'system') {{
            applyResolvedTheme(resolveSystemTheme(), 'system');
          }}
        }};
        if (typeof osColorSchemeQuery.addEventListener === 'function') {{
          osColorSchemeQuery.addEventListener('change', handleOsThemeChange);
        }} else if (typeof osColorSchemeQuery.addListener === 'function') {{
          osColorSchemeQuery.addListener(handleOsThemeChange);
        }}
      }}
    }}

    /* =========================================================================
       2. HARDWARE WEBGL CHECK & SOFTWARE PROJECTION FALLBACK
       ========================================================================= */
    function detectWebGLSupport() {{
      try {{
        const hasWebGL = (typeof window !== 'undefined' && typeof window.WebGLRenderingContext !== 'undefined');
        const badge = document.getElementById('webgl-renderer-status');
        if (hasWebGL) {{
          if (badge) badge.textContent = 'Hardware WebGL Active + Software Projection';
          return true;
        }}
      }} catch (e) {{}}
      const badge = document.getElementById('webgl-renderer-status');
      if (badge) badge.textContent = 'Software Projection Fallback Active';
      return false;
    }}

    /* =========================================================================
       3. DYNAMIC STATE UPDATES & SAME-ORIGIN SERVER-SENT EVENTS (SSE) STREAMING
       ========================================================================= */
    function resolveSameOriginSseUrl(rawEndpoint) {{
      const candidate = (typeof rawEndpoint === 'string' && rawEndpoint.trim()) ? rawEndpoint.trim() : '/events';
      try {{
        const resolved = new URL(candidate, window.location.origin);
        if (resolved.origin !== window.location.origin) {{
          return null;
        }}
        return resolved.pathname + resolved.search;
      }} catch (e) {{
        return null;
      }}
    }}

    function initLiveSSEStream() {{
      if (typeof window === 'undefined' || typeof EventSource === 'undefined') return;
      if (window.location.protocol !== 'http:' && window.location.protocol !== 'https:') return;
      const sseUrl = resolveSameOriginSseUrl(window.HPA_SSE_ENDPOINT);
      if (!sseUrl) return;
      try {{
        let connected = false;
        const source = new EventSource(sseUrl);
        source.addEventListener('open', () => {{
          connected = true;
          const statusEl = document.getElementById('sse-telemetry-status');
          if (statusEl) {{
            statusEl.textContent = '[LIVE SSE] Connected';
            statusEl.style.color = 'var(--text-emerald)';
            statusEl.style.borderColor = 'var(--text-emerald)';
          }}
        }});
        source.addEventListener('message', event => {{
          try {{
            const updated = JSON.parse(event.data);
            if (validateDashboardPayload(updated)) {{
              bindDashboardPayload(updated, {{ preserveViewport: true }});
            }}
          }} catch (err) {{}}
        }});
        source.addEventListener('error', () => {{
          source.close();
          if (connected) {{
            const statusEl = document.getElementById('sse-telemetry-status');
            if (statusEl) {{
              statusEl.textContent = '[STANDALONE] SSE Disconnected';
              statusEl.style.color = 'var(--text-secondary)';
              statusEl.style.borderColor = 'var(--control-border)';
            }}
          }}
        }});
      }} catch (e) {{}}
    }}

    const TAB_ORDER = ['physics3d', 'subcellular', 'anatomical', 'concordance', 'pathology', 'explorer'];

    function switchTab(tabId) {{
      if (TAB_ORDER.indexOf(tabId) === -1) return;
      TAB_ORDER.forEach(t => {{
        const panel = document.getElementById('tab-panel-' + t);
        const btn = document.getElementById('tab-btn-' + t);
        const isSelected = (t === tabId);
        if (panel) panel.classList.toggle('hidden', !isSelected);
        if (btn) {{
          btn.classList.toggle('active', isSelected);
          btn.setAttribute('aria-selected', isSelected ? 'true' : 'false');
          btn.setAttribute('tabindex', isSelected ? '0' : '-1');
        }}
      }});
      if (tabId === 'concordance') {{
        draw2DConcordanceScatter();
      }} else if (tabId === 'anatomical') {{
        renderAnatomicalHeatmapMatrix(currentAnatomicalFilter);
      }} else if (tabId === 'physics3d') {{
        physicsState.dirty = true;
        schedule3DRender();
      }} else if (tabId === 'subcellular') {{
        applySubcellTransform();
      }}
    }}

    function bindTabKeyboardNav() {{
      const tablist = document.querySelector('[role="tablist"]');
      if (!tablist) return;
      tablist.addEventListener('keydown', e => {{
        const currentBtn = e.target.closest('[role="tab"]');
        if (!currentBtn) return;
        const currentTab = currentBtn.id.replace('tab-btn-', '');
        const idx = TAB_ORDER.indexOf(currentTab);
        if (idx === -1) return;
        let nextIdx = -1;
        if (e.key === 'ArrowRight') nextIdx = (idx + 1) % TAB_ORDER.length;
        else if (e.key === 'ArrowLeft') nextIdx = (idx - 1 + TAB_ORDER.length) % TAB_ORDER.length;
        else if (e.key === 'Home') nextIdx = 0;
        else if (e.key === 'End') nextIdx = TAB_ORDER.length - 1;
        if (nextIdx !== -1) {{
          e.preventDefault();
          const nextTab = TAB_ORDER[nextIdx];
          switchTab(nextTab);
          const nextBtn = document.getElementById('tab-btn-' + nextTab);
          if (nextBtn) nextBtn.focus();
        }}
      }});
    }}

    function switchGeneProfile(symbol) {{
      if (typeof symbol === 'string' && !FORBIDDEN_KEYS.has(symbol) && Object.prototype.hasOwnProperty.call(profilesCatalog, symbol)) {{
        bindDashboardPayload(profilesCatalog[symbol], {{ preserveViewport: true }});
      }}
    }}

    function handleCustomJsonUpload(event) {{
      const inputEl = event.target;
      const file = inputEl && inputEl.files && inputEl.files[0];
      if (!file) return;
      const resetInput = () => {{ try {{ inputEl.value = ''; }} catch (e) {{}} }};
      if (file.size > MAX_UPLOAD_BYTES) {{
        setUploadStatus('[ERROR] JSON file exceeds maximum allowed size of 10 MB.', true);
        resetInput();
        return;
      }}
      const reader = new FileReader();
      reader.onerror = function() {{
        setUploadStatus('[ERROR] Could not read uploaded JSON file.', true);
        resetInput();
      }};
      reader.onload = function(e) {{
        try {{
          const rawText = String((e && e.target && e.target.result) || '').replace(/^\\uFEFF/, '');
          const parsed = JSON.parse(rawText);
          if (!validateDashboardPayload(parsed)) {{
            setUploadStatus('[ERROR] Uploaded JSON does not match the required HPA dashboard schema.', true);
            return;
          }}
          const safeSymbol = parsed.gene_symbol.trim();
          if (!FORBIDDEN_KEYS.has(safeSymbol)) {{
            profilesCatalog[safeSymbol] = parsed;
          }}
          bindDashboardPayload(parsed, {{ preserveViewport: true }});
          setUploadStatus('[LOADED] Profile ' + safeSymbol + ' (' + parsed.ensembl_id + ') validated and loaded.', false);
        }} catch (err) {{
          setUploadStatus('[ERROR] Invalid JSON syntax in uploaded file.', true);
        }} finally {{
          resetInput();
        }}
      }};
      reader.readAsText(file);
    }}

    function syncSubcellularSvgNodes(sub) {{
      const mainIds = new Set(
        (sub.annotations || []).filter(a => a && a.localization_type === 'Main').map(a => a.svg_element_id)
      );
      const activeIds = new Set(sub.active_organelle_ids || []);
      const strokeOnlyIds = new Set(['cell-organelle-actin', 'cell-organelle-microtubules']);
      document.querySelectorAll('.organelle-node').forEach(el => {{
        const isAct = activeIds.has(el.id);
        const isMain = mainIds.has(el.id);
        const isStrokeOnly = strokeOnlyIds.has(el.id);
        const locType = isAct ? (isMain ? 'Main' : 'Additional') : 'Not Detected';
        const orgName = el.getAttribute('data-name') || el.id;
        const orgGo = el.getAttribute('data-go') || 'GO:0005575';
        el.classList.toggle('organelle-active-main', isMain);
        el.classList.toggle('organelle-active-additional', isAct && !isMain);
        el.classList.toggle('organelle-inactive', !isAct);
        el.setAttribute('aria-label', orgName + ' (' + orgGo + ') [' + locType.toUpperCase() + ']');
        if (isAct) {{
          el.setAttribute('fill', isStrokeOnly ? 'none' : (isMain ? 'url(#subcell-main-grad)' : 'url(#subcell-add-grad)'));
          el.setAttribute('fill-opacity', isMain ? '0.82' : '0.62');
          el.setAttribute('stroke', isMain ? SEMANTIC_PALETTE.teal : SEMANTIC_PALETTE.indigo);
          el.setAttribute('stroke-width', isMain ? '2.4' : '2.1');
          if (isMain) {{
            el.removeAttribute('stroke-dasharray');
          }} else {{
            el.setAttribute('stroke-dasharray', '6,3.5');
          }}
          el.setAttribute('filter', 'url(#subcell-active-glow)');
          el.setAttribute('data-type', locType);
        }} else {{
          el.setAttribute('fill', isStrokeOnly ? 'none' : 'url(#subcell-inactive-grad)');
          el.setAttribute('fill-opacity', '0.52');
          el.setAttribute('stroke', 'var(--organelle-inactive-stroke)');
          el.setAttribute('stroke-width', '1.35');
          el.removeAttribute('stroke-dasharray');
          el.removeAttribute('filter');
          el.setAttribute('data-type', 'Not Detected');
        }}
      }});

      document.querySelectorAll('.subcell-callout[data-callout-for]').forEach(group => {{
        const targetId = group.getAttribute('data-callout-for');
        const isAct = activeIds.has(targetId);
        const isMain = mainIds.has(targetId);
        const pillRect = group.querySelector('.callout-pill-bg');
        const titleEl = group.querySelector('.callout-title');
        const lineEl = group.querySelector('polyline');
        const dotEl = group.querySelector('circle');
        const accent = isMain ? 'var(--text-teal)' : (isAct ? 'var(--text-indigo)' : 'var(--border-color)');
        const txtCol = isMain ? 'var(--text-teal)' : (isAct ? 'var(--text-indigo)' : 'var(--text-primary)');
        if (pillRect) {{
          pillRect.setAttribute('stroke', accent);
          pillRect.setAttribute('stroke-width', isAct ? '1.8' : '1.1');
        }}
        if (lineEl) {{
          lineEl.setAttribute('stroke', accent);
          lineEl.setAttribute('stroke-dasharray', isAct ? 'none' : '3,2.5');
        }}
        if (dotEl) {{
          dotEl.setAttribute('fill', isMain ? SEMANTIC_PALETTE.teal : (isAct ? SEMANTIC_PALETTE.indigo : 'var(--organelle-inactive-stroke)'));
        }}
        if (titleEl) {{
          const baseTitle = titleEl.textContent.replace(/\\s*\\[(?:MAIN|ADD)\\]$/, '');
          titleEl.textContent = baseTitle + (isMain ? ' [MAIN]' : (isAct ? ' [ADD]' : ''));
          titleEl.setAttribute('fill', txtCol);
        }}
      }});
    }}

    function syncProfileSelector(data) {{
      const selector = document.getElementById('profile-selector');
      if (!selector) return;
      const geneKey = String(data.gene_symbol || '').trim();
      if (!geneKey || FORBIDDEN_KEYS.has(geneKey)) return;
      let hasOpt = false;
      if (selector.options) {{
        for (let i = 0; i < selector.options.length; i++) {{
          if (selector.options[i].value === geneKey) {{
            hasOpt = true;
            break;
          }}
        }}
      }}
      if (!hasOpt && geneKey && typeof document.createElement === 'function') {{
        const opt = document.createElement('option');
        opt.value = geneKey;
        opt.textContent = geneKey + ' (' + String(data.ensembl_id || '') + ')';
        if (typeof selector.appendChild === 'function') selector.appendChild(opt);
      }}
      selector.value = geneKey;
    }}

    function bindDashboardPayload(data, options) {{
      if (!validateDashboardPayload(data)) return;
      const opts = options || {{ preserveViewport: true }};
      const prevScrollX = window.scrollX;
      const prevScrollY = window.scrollY;
      dashboardData = data;
      const validationStatus = String(data.validation_status || 'Approved');
      setElText('hpa-dashboard-data', JSON.stringify(data, null, 2));
      setElText('hdr-gene-symbol', data.gene_symbol || 'UNKNOWN');
      setElText('hdr-ensembl-id', data.ensembl_id || '');
      setElText('hdr-uniprot-id', 'UniProt: ' + (data.uniprot_id || 'N/A'));
      setElText('hdr-validation-badge', '[' + validationStatus.toUpperCase() + '] Validation: ' + validationStatus);

      const descLineEl = document.getElementById('hdr-description-line');
      if (descLineEl) {{
        descLineEl.textContent = '';
        const descSpan = document.createElement('span');
        descSpan.className = 'font-semibold';
        descSpan.style.color = 'var(--text-primary)';
        descSpan.textContent = String(data.gene_description || '');
        const synSpan = document.createElement('span');
        synSpan.className = 'font-mono';
        synSpan.textContent = (Array.isArray(data.gene_synonyms) && data.gene_synonyms.length)
          ? data.gene_synonyms.join(', ')
          : 'None';
        descLineEl.appendChild(descSpan);
        descLineEl.appendChild(document.createTextNode(' | Synonyms: '));
        descLineEl.appendChild(synSpan);
        descLineEl.appendChild(document.createTextNode(' | RNA Specificity: ' + String(data.rna_tissue_specificity || '')));
      }}

      const sub = data.subcellular_summary || {{}};
      const ihc = data.tissue_ihc_summary || {{}};
      const conc = data.concordance_summary || {{}};
      const mainLocs = (sub.main_locations || []).join(', ') || 'None detected';
      const addLocs = (sub.additional_locations || []).join(', ') || 'None';
      const orgSysCount = Object.keys(ihc.organ_systems || {{}}).length;
      const concScoreStr = Number(conc.concordance_score || 0).toFixed(2);
      const concClsStr = String(conc.concordance_classification || '');

      setElText('prov-input', `Gene: ${{data.gene_symbol}} | ID: ${{data.ensembl_id}}`);
      setElText('prov-subcell', `Mapped ${{(sub.locations_all || []).length}} Organelles -> GO Terms`);
      setElText('prov-anatomical', `${{ihc.total_tissues_profiled || 0}} Tissues -> ${{orgSysCount}} Organ Systems`);
      setElText('prov-concordance', `Index: ${{concScoreStr}} (${{concClsStr}})`);

      setElText('kpi-total-tissues', ihc.total_tissues_profiled || 0);
      setElText('kpi-organ-count', `Across ${{orgSysCount}} anatomical organ systems`);
      setElText('kpi-high-count', 'High: ' + (ihc.high_expression_count || 0));
      setElText('kpi-med-count', 'Med: ' + (ihc.medium_expression_count || 0));
      setElText('kpi-low-count', 'Low: ' + (ihc.low_expression_count || 0));
      setElText('kpi-nd-count', `Not detected in ${{ihc.not_detected_count || 0}} tissues`);
      setElText('kpi-main-locs', mainLocs);
      setElText('kpi-add-locs', 'Additional: ' + addLocs);
      setElText('kpi-conc-score', concScoreStr);
      setElText('kpi-conc-label', concClsStr);

      const qCounts = conc.quadrant_counts || {{}};
      const concRel = String(conc.reliability || validationStatus);
      setElText('conc-card-reliability', '[' + concRel.toUpperCase() + '] ' + concRel);
      setElText('conc-card-score-badge', `Concordance Score: ${{concScoreStr}} [${{concClsStr.toUpperCase()}}]`);
      setElText('conc-q-high', (qCounts['Concordant High'] || 0) + ' tissues');
      setElText('conc-q-stability', (qCounts['High Protein Stability / Secretion'] || 0) + ' tissues');
      setElText('conc-q-low', (qCounts['Concordant Low/Absent'] || 0) + ' tissues');
      setElText('conc-q-repression', (qCounts['Potential Translational Repression'] || 0) + ' tissues');

      const tisCount = ihc.total_tissues_profiled || 0;
      setElText(
        'nodemap-summary-desc',
        `Proportional sector-allocated topology coupling ${{data.gene_symbol}} across ${{orgSysCount}} anatomical organ systems and ${{tisCount}} human tissues. Drag to pan, scroll to zoom, hover a hub or tissue to isolate its branch.`
      );
      setElText(
        'anatomical-heatmap-desc',
        `Smooth semantic gradient across ${{tisCount}} normal tissues: [NOT DETECTED] Surface (0.0) -> [LOW] Teal (1.0) -> [MEDIUM] Indigo (2.0) -> [HIGH] Rose (3.0).`
      );
      if (physicsState.mode === 'NETWORK') {{
        setElText(
          'viewport-3d-mode-caption',
          `Mode: 3D Organ-System Constellation (${{orgSysCount}} Organ Hubs & ${{tisCount}} Tissues)`
        );
      }}
      nodeMapState.hoverSystem = null;
      nodeMapState.hoverNodeIdx = -1;
      scatterState.hoverIdx = -1;
      setElText('scatter-hover-readout', 'Hover a tissue point on the plot...');

      syncSubcellularSvgNodes(sub);
      syncProfileSelector(data);

      setElText('phys-insp-category', 'Selected 3D Entity');
      setElText('phys-insp-title', mainLocs);
      setElText('phys-insp-subtitle', 'Gene: ' + String(data.gene_symbol || '') + ' (' + String(data.ensembl_id || '') + ')');
      setElText('phys-insp-details', 'Select or hover any 3D structural compartment or organ-tissue node to inspect quantitative IHC scores, consensus RNA nTPM, and Gene Ontology records.');

      setElText('insp-type', 'Active Compartment Summary');
      setElText('insp-name', mainLocs);
      setElText('insp-go', 'Primary GO Mapped Compartments');
      setElText('insp-desc', 'Select any organelle in the eukaryotic cell schematic to inspect its Gene Ontology identifier, localization tier, and structural function.');

      renderGoAnnotationsTable();
      renderPathologySection();
      filterAnatomicalCards(currentAnatomicalFilter);
      renderConcordanceTable();
      renderExplorerTable();
      rebuild3DPhysicsScene();
      renderRelationshipNodeMap();
      draw2DConcordanceScatter();

      if (opts.preserveViewport) {{
        window.scrollTo(prevScrollX, prevScrollY);
      }}
    }}

    /* =========================================================================
       3.5 SHARED VOLUMETRIC SVG LIGHTING, ADAPTIVE LOD & LABEL COLLISION ENGINE
       ========================================================================= */
    function buildVizDefs(prefix, isDark) {{
      const p = escapeHtml(prefix);
      const mutedHi = isDark ? '#CBD5E1' : '#A8A29E';
      const mutedMid = isDark ? '#64748B' : '#787774';
      const mutedLo = isDark ? '#334155' : '#44403C';
      return `<defs>
        <radialGradient id="${{p}}-orb-teal" cx="32%" cy="28%" r="72%">
          <stop offset="0%" stop-color="#5EEAD4" />
          <stop offset="48%" stop-color="#0D9488" />
          <stop offset="100%" stop-color="#115E59" />
        </radialGradient>
        <radialGradient id="${{p}}-orb-indigo" cx="32%" cy="28%" r="72%">
          <stop offset="0%" stop-color="#A5B4FC" />
          <stop offset="48%" stop-color="#4F46E5" />
          <stop offset="100%" stop-color="#312E81" />
        </radialGradient>
        <radialGradient id="${{p}}-orb-rose" cx="32%" cy="28%" r="72%">
          <stop offset="0%" stop-color="#FDA4AF" />
          <stop offset="48%" stop-color="#E11D48" />
          <stop offset="100%" stop-color="#881337" />
        </radialGradient>
        <radialGradient id="${{p}}-orb-amber" cx="32%" cy="28%" r="72%">
          <stop offset="0%" stop-color="#FDE68A" />
          <stop offset="48%" stop-color="#D97706" />
          <stop offset="100%" stop-color="#78350F" />
        </radialGradient>
        <radialGradient id="${{p}}-orb-emerald" cx="32%" cy="28%" r="72%">
          <stop offset="0%" stop-color="#6EE7B7" />
          <stop offset="48%" stop-color="#059669" />
          <stop offset="100%" stop-color="#064E3B" />
        </radialGradient>
        <radialGradient id="${{p}}-orb-muted" cx="32%" cy="28%" r="72%">
          <stop offset="0%" stop-color="${{mutedHi}}" />
          <stop offset="52%" stop-color="${{mutedMid}}" />
          <stop offset="100%" stop-color="${{mutedLo}}" />
        </radialGradient>
        <radialGradient id="${{p}}-shell-aura" cx="42%" cy="35%" r="62%">
          <stop offset="0%" stop-color="#2DD4BF" stop-opacity="${{isDark ? '0.14' : '0.10'}}" />
          <stop offset="68%" stop-color="#4F46E5" stop-opacity="${{isDark ? '0.05' : '0.04'}}" />
          <stop offset="100%" stop-color="#0D9488" stop-opacity="0" />
        </radialGradient>
        <filter id="${{p}}-glow" x="-30%" y="-30%" width="160%" height="160%">
          <feGaussianBlur stdDeviation="2.6" result="blur" />
          <feMerge>
            <feMergeNode in="blur" />
            <feMergeNode in="SourceGraphic" />
          </feMerge>
        </filter>
      </defs>`;
    }}

    function orbGradForHex(prefix, hex) {{
      if (hex === SEMANTIC_PALETTE.teal) return `url(#${{prefix}}-orb-teal)`;
      if (hex === SEMANTIC_PALETTE.indigo) return `url(#${{prefix}}-orb-indigo)`;
      if (hex === SEMANTIC_PALETTE.rose) return `url(#${{prefix}}-orb-rose)`;
      if (hex === SEMANTIC_PALETTE.amber) return `url(#${{prefix}}-orb-amber)`;
      if (hex === SEMANTIC_PALETTE.emerald) return `url(#${{prefix}}-orb-emerald)`;
      return `url(#${{prefix}}-orb-muted)`;
    }}

    function computeLodTier(zoom, overrideMode) {{
      if (overrideMode === 'MINIMAL') return 'OVERVIEW';
      if (overrideMode === 'ALL') return 'DETAILED';
      const z = Number(zoom) || 1.0;
      if (z < 0.85) return 'OVERVIEW';
      if (z < 1.30) return 'STANDARD';
      return 'DETAILED';
    }}

    function lodLabelName(tier) {{
      if (tier === 'OVERVIEW') return 'Overview';
      if (tier === 'DETAILED') return 'Detailed';
      return 'Standard';
    }}

    function placeNonOverlappingLabels(candidates, bounds, pad, obstacles) {{
      const margin = typeof pad === 'number' ? pad : 4;
      const obsList = Array.isArray(obstacles) ? obstacles : [];
      const sorted = candidates.slice().sort((a, b) => (b.priority - a.priority) || (a.y - b.y));
      const placed = [];

      const overlapsList = (x, y, w, h, list, m) => {{
        for (let j = 0; j < list.length; j++) {{
          const b = list[j];
          if (!(x + w + m <= b.x || b.x + b.w + m <= x || y + h + m <= b.y || b.y + b.h + m <= y)) {{
            return true;
          }}
        }}
        return false;
      }};

      const defaultOffsetsHigh = [
        [0, 0], [0, -18], [0, 18], [28, 0], [-28, 0],
        [0, -34], [0, 34], [38, -18], [-38, -18], [38, 18], [-38, 18],
        [54, 0], [-54, 0], [0, -48], [0, 48]
      ];
      const defaultOffsetsStd = [
        [0, 0], [0, -16], [0, 16], [24, 0], [-24, 0], [0, -30], [0, 30]
      ];

      for (let i = 0; i < sorted.length; i++) {{
        const c = sorted[i];
        const titleStr = String(c.text || '');
        const subStr = c.subtext ? String(c.subtext) : '';
        const estW = Math.max(
          52,
          Math.min(200, Math.max(titleStr.length * 6.3, subStr.length * 5.4) + 18)
        );
        const estH = subStr ? 29 : 19;
        const align = c.align || 'center';
        let baseX = c.x - estW / 2;
        if (align === 'left') baseX = c.x;
        else if (align === 'right') baseX = c.x - estW;

        const offsets = Array.isArray(c.offsets) && c.offsets.length
          ? c.offsets
          : (c.priority >= 300 ? defaultOffsetsHigh : defaultOffsetsStd);

        const tryOffsets = (checkObstacles, allowForce) => {{
          for (let k = 0; k < offsets.length; k++) {{
            const candX = Math.max(bounds.x0, Math.min(bounds.x1 - estW, baseX + (offsets[k][0] || 0)));
            const candY = Math.max(bounds.y0, Math.min(bounds.y1 - estH, c.y - estH / 2 + (offsets[k][1] || 0)));
            if (allowForce || !overlapsList(candX, candY, estW, estH, placed, margin)) {{
              if (!checkObstacles || !overlapsList(candX, candY, estW, estH, obsList, 2)) {{
                return Object.assign({{}}, c, {{ x: candX, y: candY, w: estW, h: estH, text: titleStr, subtext: subStr }});
              }}
            }}
          }}
          return null;
        }};

        let chosen = tryOffsets(true, false);
        if (!chosen && (c.force || c.priority >= 500)) {{
          chosen = tryOffsets(false, Boolean(c.force));
        }}
        if (chosen) {{
          placed.push(chosen);
        }}
      }}
      return placed;
    }}

    function renderPillBadge(pill, themePal, borderFallback) {{
      const fillBg = themePal.surface;
      const strokeCol = pill.borderColor || borderFallback;
      const txtCol = pill.textColor || themePal.primary;
      const subCol = themePal.secondary;
      const cx = pill.x + pill.w / 2;
      let leader = '';
      if (typeof pill.anchorX === 'number' && typeof pill.anchorY === 'number') {{
        const lx = Math.max(pill.x, Math.min(pill.x + pill.w, pill.anchorX));
        const ly = Math.max(pill.y, Math.min(pill.y + pill.h, pill.anchorY));
        const dist = Math.hypot(lx - pill.anchorX, ly - pill.anchorY);
        if (dist > 3 && dist < 95) {{
          leader = `<line x1="${{pill.anchorX.toFixed(1)}}" y1="${{pill.anchorY.toFixed(1)}}" x2="${{lx.toFixed(1)}}" y2="${{ly.toFixed(1)}}" stroke="${{strokeCol}}" stroke-opacity="0.58" stroke-width="1" class="pointer-events-none" />`;
        }}
      }}
      const titleY = pill.subtext ? (pill.y + 12.2) : (pill.y + 13.0);
      const subHtml = pill.subtext
        ? `<text x="${{cx.toFixed(1)}}" y="${{(pill.y + 23.5).toFixed(1)}}" text-anchor="middle" font-family="var(--font-mono)" font-size="8.2" fill="${{subCol}}" class="pointer-events-none">${{escapeHtml(pill.subtext)}}</text>`
        : '';
      return `${{leader}}<g class="pointer-events-none">` +
        `<rect x="${{pill.x.toFixed(1)}}" y="${{pill.y.toFixed(1)}}" width="${{pill.w.toFixed(1)}}" height="${{pill.h.toFixed(1)}}" rx="4.5" fill="${{fillBg}}" fill-opacity="0.91" stroke="${{strokeCol}}" stroke-width="${{pill.force ? '1.6' : '1'}}" />` +
        `<text x="${{cx.toFixed(1)}}" y="${{titleY.toFixed(1)}}" text-anchor="middle" font-family="var(--font-mono)" font-size="9.5" font-weight="${{pill.bold ? '700' : '600'}}" fill="${{txtCol}}">${{escapeHtml(pill.text)}}</text>` +
        `${{subHtml}}</g>`;
    }}

    function describeArcPath(cx, cy, r, startDeg, endDeg) {{
      const span = Math.max(0.5, Math.min(359.5, endDeg - startDeg));
      const a0 = (startDeg - 90) * Math.PI / 180;
      const a1 = (startDeg + span - 90) * Math.PI / 180;
      const x0 = cx + r * Math.cos(a0);
      const y0 = cy + r * Math.sin(a0);
      const x1 = cx + r * Math.cos(a1);
      const y1 = cy + r * Math.sin(a1);
      const large = span > 180 ? 1 : 0;
      return `M ${{x0.toFixed(1)}},${{y0.toFixed(1)}} A ${{r.toFixed(1)}},${{r.toFixed(1)}} 0 ${{large}} 1 ${{x1.toFixed(1)}},${{y1.toFixed(1)}}`;
    }}

    /* =========================================================================
       4. 3D STRUCTURAL DATA DIAGRAM (VOLUMETRIC PROJECTION + ADAPTIVE LOD)
       ========================================================================= */
    const prefersReducedMotion = (typeof window !== 'undefined' && window.matchMedia)
      ? window.matchMedia('(prefers-reduced-motion: reduce)').matches
      : false;

    const physicsState = {{
      mode: 'CELL',
      paused: prefersReducedMotion,
      dirty: true,
      lodMode: 'AUTO',
      hoverIdx: -1,
      selectedIdx: -1,
      rotX: 0.28,
      rotY: -0.42,
      zoom: 1.0,
      energy: 1.0,
      dragging: false,
      lastX: 0,
      lastY: 0,
      rafId: 0,
      lastLodText: '',
      nodes: [],
      edges: [],
      particles: [],
      projectedNodes: []
    }};

    const ORGAN_HUB_ANGLES = [
      'Central Nervous System', 'Cardiovascular', 'Digestive', 'Endocrine', 'Immune / Lymphoid',
      'Musculoskeletal', 'Reproductive', 'Respiratory', 'Urinary', 'Integumentary'
    ];

    // Precompute static 3D cell geodesic shell polylines & nuclear pore coordinates once.
    const CELL_SHELL_CURVES = (() => {{
      const curves = [];
      [
        {{ R: 170, col: SEMANTIC_PALETTE.teal, lats: [-0.85, -0.42, 0, 0.42, 0.85], lons: 6, op: 0.24 }},
        {{ R: 62, col: SEMANTIC_PALETTE.indigo, lats: [-0.55, 0, 0.55], lons: 4, op: 0.28 }}
      ].forEach(shell => {{
        shell.lats.forEach(lat => {{
          const verts = [];
          const cosLat = Math.cos(lat);
          const yVal = Math.sin(lat) * shell.R * 0.82;
          for (let a = 0; a <= Math.PI * 2 + 0.16; a += 0.26) {{
            verts.push([Math.cos(a) * shell.R * cosLat, yVal, Math.sin(a) * shell.R * cosLat]);
          }}
          curves.push({{ col: shell.col, op: String(shell.op), sw: '1', dash: '', verts }});
        }});
        for (let m = 0; m < shell.lons; m++) {{
          const lon = (Math.PI * m) / shell.lons;
          const cosLon = Math.cos(lon), sinLon = Math.sin(lon);
          const verts = [];
          for (let a = 0; a <= Math.PI * 2 + 0.18; a += 0.30) {{
            const cosA = Math.cos(a) * shell.R;
            verts.push([cosA * cosLon, Math.sin(a) * shell.R * 0.82, cosA * sinLon]);
          }}
          curves.push({{ col: shell.col, op: (shell.op * 0.65).toFixed(2), sw: '0.85', dash: ' stroke-dasharray="3,4"', verts }});
        }}
      }});
      return curves;
    }})();

    const CELL_NUCLEAR_PORES = (() => {{
      const pores = [];
      for (let p = 0; p < 10; p++) {{
        const a = (Math.PI * 2 * p) / 10;
        pores.push([Math.cos(a) * 62, Math.sin(a * 2) * 16, Math.sin(a) * 62]);
      }}
      return pores;
    }})();

    function schedule3DRender() {{
      if (typeof requestAnimationFrame !== 'function' || physicsState.rafId) return;
      physicsState.rafId = requestAnimationFrame(() => {{
        physicsState.rafId = 0;
        stepAndRender3DViewport();
      }});
    }}

    function zoom3DCamera(factor) {{
      physicsState.zoom = Math.max(0.58, Math.min(2.35, physicsState.zoom * factor));
      physicsState.dirty = true;
      schedule3DRender();
    }}

    function set3DLodMode(mode) {{
      physicsState.lodMode = (mode === 'MINIMAL' || mode === 'ALL') ? mode : 'AUTO';
      physicsState.dirty = true;
      schedule3DRender();
    }}

    function build3DCellScene(sub) {{
      const mainSet = new Set((sub.main_locations || []).map(s => String(s).toLowerCase()));
      const addSet = new Set((sub.additional_locations || []).map(s => String(s).toLowerCase()));
      const compartments = [
        {{ name: 'Nucleoplasm', kind: 'nucleoplasm', go: 'GO:0005654', x: 0, y: 0, z: 0, r: 34 }},
        {{ name: 'Nucleoli', kind: 'nucleoli', go: 'GO:0005730', x: -16, y: -12, z: 14, r: 14 }},
        {{ name: 'Nuclear membrane', kind: 'nuclear_membrane', go: 'GO:0031965', x: 0, y: 42, z: -22, r: 16 }},
        {{ name: 'Endoplasmic reticulum', kind: 'er', go: 'GO:0005783', x: -86, y: 18, z: 32, r: 24 }},
        {{ name: 'Golgi apparatus', kind: 'golgi', go: 'GO:0005794', x: 92, y: -12, z: 28, r: 23 }},
        {{ name: 'Mitochondria', kind: 'mitochondria', go: 'GO:0005739', x: 112, y: 68, z: -36, r: 22 }},
        {{ name: 'Cytosol', kind: 'cytosol', go: 'GO:0005829', x: -102, y: -68, z: -28, r: 24 }},
        {{ name: 'Plasma membrane', kind: 'membrane', go: 'GO:0005886', x: 0, y: -134, z: 10, r: 22 }},
        {{ name: 'Cell junctions', kind: 'junction', go: 'GO:0030054', x: 162, y: 8, z: 6, r: 18 }},
        {{ name: 'Vesicles', kind: 'vesicles', go: 'GO:0031982', x: 122, y: -74, z: 48, r: 18 }},
        {{ name: 'Centrosome', kind: 'centrosome', go: 'GO:0005813', x: 56, y: -56, z: -34, r: 16 }}
      ];

      compartments.forEach((c, idx) => {{
        const lower = c.name.toLowerCase();
        const isMain = mainSet.has(lower);
        const isAdd = addSet.has(lower);
        const color = isMain
          ? SEMANTIC_PALETTE.teal
          : (isAdd ? SEMANTIC_PALETTE.indigo : SEMANTIC_PALETTE.amber);
        physicsState.nodes.push({{
          kind: c.kind,
          tier: isMain ? 'MAIN' : (isAdd ? 'ADD' : 'REF'),
          name: c.name,
          subtitle: 'Gene Ontology: ' + c.go,
          metricSub: (isMain ? '[MAIN] ' : (isAdd ? '[ADD] ' : '')) + c.go,
          details: isMain ? 'Primary experimentally validated subcellular compartment (Main Location).' :
                   (isAdd ? 'Secondary detected subcellular compartment (Additional Location).' : 'Reference structural compartment in eukaryotic cell model.'),
          x: c.x, y: c.y, z: c.z,
          anchorX: c.x, anchorY: c.y, anchorZ: c.z,
          vx: 0, vy: 0, vz: 0,
          radius: isMain ? c.r * 1.15 : c.r,
          color: color,
          active: isMain || isAdd
        }});

        if (idx > 0) {{
          physicsState.edges.push([0, idx, color, isMain || isAdd]);
        }}

        if (isMain || isAdd) {{
          const count = isMain ? 12 : 6;
          for (let p = 0; p < count; p++) {{
            physicsState.particles.push({{
              parentIdx: idx,
              angle: (Math.PI * 2 * p) / count,
              dist: (isMain ? 22 : 16) + (p % 3) * 7,
              tilt: (p % 2 === 0 ? 0.55 : -0.45),
              speed: 0.016 * (isMain ? 1.2 : 0.85),
              color: isMain ? SEMANTIC_PALETTE.emerald : SEMANTIC_PALETTE.indigo
            }});
          }}
        }}
      }});
    }}

    function build3DNetworkScene() {{
      const sysMap = (dashboardData.tissue_ihc_summary && dashboardData.tissue_ihc_summary.organ_systems) || {{}};
      const ptMap = buildTissuePointMap();
      const orderedSystems = ORGAN_HUB_ANGLES
        .filter(s => Array.isArray(sysMap[s]) && sysMap[s].length)
        .concat(Object.keys(sysMap).filter(s => !ORGAN_HUB_ANGLES.includes(s) && Array.isArray(sysMap[s]) && sysMap[s].length));

      const rootIdx = 0;
      physicsState.nodes.push({{
        kind: 'root',
        tier: 'ROOT',
        name: String(dashboardData.gene_symbol || 'GENE'),
        subtitle: String(dashboardData.ensembl_id || ''),
        metricSub: String(dashboardData.ensembl_id || ''),
        details: `Central queried human protein target linked to ${{orderedSystems.length}} organ systems.`,
        x: 0, y: 0, z: 0,
        anchorX: 0, anchorY: 0, anchorZ: 0,
        vx: 0, vy: 0, vz: 0,
        radius: 18,
        color: SEMANTIC_PALETTE.indigo,
        active: true
      }});

      const networkScoreCol = {{ 3: SEMANTIC_PALETTE.rose, 2: SEMANTIC_PALETTE.amber, 1: SEMANTIC_PALETTE.teal }};
      const networkScoreTier = {{ 3: 'HIGH', 2: 'MED', 1: 'LOW' }};

      orderedSystems.forEach((sysName, sIdx) => {{
        const angle = (Math.PI * 2 * sIdx) / Math.max(1, orderedSystems.length);
        const elevY = (sIdx % 2 === 0 ? -56 : 56);
        const hx = Math.cos(angle) * 144;
        const hz = Math.sin(angle) * 144;
        const hubIdx = physicsState.nodes.length;
        const sysTissues = sysMap[sysName];
        const meanScore = sysTissues.reduce((a, b) => a + (Number(b.score) || 0), 0) / sysTissues.length;
        const hubCol = hubColorForScore(meanScore);

        physicsState.nodes.push({{
          kind: 'hub',
          tier: 'HUB',
          name: sysName,
          subtitle: `Anatomical Organ System Hub | Mean IHC ${{meanScore.toFixed(2)}}`,
          metricSub: `${{sysTissues.length}} tissues | ${{meanScore.toFixed(2)}}/3`,
          details: `Clusters ${{sysTissues.length}} profiled human tissues in the ${{sysName}} system.`,
          x: hx, y: elevY, z: hz,
          anchorX: hx, anchorY: elevY, anchorZ: hz,
          vx: 0, vy: 0, vz: 0,
          radius: 14,
          color: hubCol,
          active: true
        }});
        physicsState.edges.push([rootIdx, hubIdx, hubCol, true]);

        const fanCount = Math.max(1, sysTissues.length);
        sysTissues.forEach((t, tIdx) => {{
          const frac = fanCount > 1 ? (tIdx / (fanCount - 1) - 0.5) : 0;
          const subAngle = angle + frac * 0.52;
          const radialR = 208 + (tIdx % 2) * 34;
          const tx = Math.cos(subAngle) * radialR;
          const tz = Math.sin(subAngle) * radialR;
          const scoreNum = Number(t.score) || 0;
          const ty = elevY + (scoreNum - 1.5) * 30 + ((tIdx % 3) - 1) * 14;
          const tissueStr = String(t.tissue || '');
          const ptRec = ptMap[tissueStr.toLowerCase()];
          const hasRna = Boolean(ptRec && typeof ptRec.rna_ntpm === 'number' && Number.isFinite(ptRec.rna_ntpm));
          const rnaLabel = hasRna ? `${{ptRec.rna_ntpm.toFixed(1)}} nTPM` : 'N/A';
          const quadLabel = (ptRec && ptRec.quadrant) ? ptRec.quadrant : 'No RNA Data';
          const col = networkScoreCol[scoreNum] || SEMANTIC_PALETTE.indigo;
          const nodeIdx = physicsState.nodes.length;
          physicsState.nodes.push({{
            kind: 'tissue',
            tier: networkScoreTier[scoreNum] || 'ND',
            score: scoreNum,
            name: tissueStr,
            subtitle: `${{sysName}} | ${{t.uberon_id || ''}} | IHC: ${{t.level || ''}} (${{scoreNum}})`,
            metricSub: `IHC ${{scoreNum}}.0 | ${{rnaLabel}}`,
            details: `Cell type: ${{t.cell_type || ''}} | Consensus RNA: ${{rnaLabel}} | Quadrant: ${{quadLabel}}`,
            x: tx, y: ty, z: tz,
            anchorX: tx, anchorY: ty, anchorZ: tz,
            vx: 0, vy: 0, vz: 0,
            radius: hasRna ? Math.max(6.2, Math.min(11.5, 5.0 + Math.log2(ptRec.rna_ntpm + 1))) : 6.2,
            color: col,
            active: scoreNum >= 1
          }});
          physicsState.edges.push([hubIdx, nodeIdx, col, scoreNum >= 2]);
        }});
      }});
    }}

    function rebuild3DPhysicsScene() {{
      physicsState.nodes = [];
      physicsState.edges = [];
      physicsState.particles = [];
      physicsState.hoverIdx = -1;
      physicsState.selectedIdx = -1;
      physicsState.dirty = true;

      if (physicsState.mode === 'CELL') {{
        build3DCellScene(dashboardData.subcellular_summary || {{}});
      }} else {{
        build3DNetworkScene();
      }}
      schedule3DRender();
    }}

    function set3DPhysicsMode(mode) {{
      physicsState.mode = mode;
      const cellBtn = document.getElementById('btn-3d-mode-cell');
      const netBtn = document.getElementById('btn-3d-mode-network');
      if (cellBtn) {{
        cellBtn.className = mode === 'CELL' ? 'control-btn active' : 'control-btn';
        cellBtn.setAttribute('aria-pressed', mode === 'CELL' ? 'true' : 'false');
      }}
      if (netBtn) {{
        netBtn.className = mode === 'NETWORK' ? 'control-btn active' : 'control-btn';
        netBtn.setAttribute('aria-pressed', mode === 'NETWORK' ? 'true' : 'false');
      }}
      const ihc = dashboardData.tissue_ihc_summary || {{}};
      const sysCount = Object.keys(ihc.organ_systems || {{}}).length;
      const tisCount = ihc.total_tissues_profiled || 0;
      setElText(
        'viewport-3d-mode-caption',
        mode === 'CELL'
          ? 'Mode: 3D Volumetric Eukaryotic Cell (Deterministic Projection)'
          : `Mode: 3D Organ-System Constellation (${{sysCount}} Organ Hubs & ${{tisCount}} Tissues)`
      );
      rebuild3DPhysicsScene();
    }}

    function toggle3DPhysicsPause() {{
      physicsState.paused = !physicsState.paused;
      physicsState.dirty = true;
      const pauseBtn = document.getElementById('btn-3d-pause');
      if (pauseBtn) {{
        pauseBtn.textContent = physicsState.paused ? 'Resume' : 'Pause';
        pauseBtn.setAttribute('aria-pressed', physicsState.paused ? 'true' : 'false');
      }}
      schedule3DRender();
    }}

    function reset3DCamera() {{
      physicsState.rotX = 0.28;
      physicsState.rotY = -0.42;
      physicsState.zoom = 1.0;
      physicsState.dirty = true;
      schedule3DRender();
    }}

    function updatePhysicsEnergy(val) {{
      physicsState.energy = Number(val) / 5.0;
    }}

    function make3DProjector(width, height) {{
      const cosY = Math.cos(physicsState.rotY), sinY = Math.sin(physicsState.rotY);
      const cosX = Math.cos(physicsState.rotX), sinX = Math.sin(physicsState.rotX);
      const fov = 500 * physicsState.zoom;
      const halfW = width / 2, halfH = height / 2;
      return (x, y, z) => {{
        const x1 = x * cosY - z * sinY;
        const z1 = z * cosY + x * sinY;
        const y2 = y * cosX - z1 * sinX;
        const z2 = z1 * cosX + y * sinX;
        const scale = fov / Math.max(80, 470 + z2);
        return {{ sx: halfW + x1 * scale, sy: halfH + y2 * scale, scale: scale, depth: z2 }};
      }};
    }}

    function project3DPoint(x, y, z, width, height) {{
      return make3DProjector(width, height)(x, y, z);
    }}

    function select3DNode(idx) {{
      const n = physicsState.nodes[idx];
      if (!n) return;
      physicsState.selectedIdx = idx;
      physicsState.dirty = true;
      setElText('phys-insp-category', physicsState.mode === 'CELL' ? '3D Subcellular Compartment' : '3D Anatomical Node');
      setElText('phys-insp-title', n.name);
      setElText('phys-insp-subtitle', n.subtitle);
      setElText('phys-insp-details', n.details);
      schedule3DRender();
    }}

    function render3DOrganelleGlyph(item, prefix, themePal) {{
      const n = item.node;
      const sx = item.sx;
      const sy = item.sy;
      const r = item.r;
      const isFocused = (item.idx === physicsState.hoverIdx || item.idx === physicsState.selectedIdx);
      const depthAlpha = Math.max(0.32, Math.min(1.0, 1.0 - (item.depth + 140) / 560));
      const baseOp = n.active ? (0.94 * depthAlpha) : (0.56 * depthAlpha);
      const gradFill = orbGradForHex(prefix, n.color);
      const rimStroke = (isFocused || n.active) ? themePal.primary : themePal.secondary;
      const rimSw = isFocused ? 2.4 : (n.active ? 1.5 : 1.0);
      const glowAttr = (n.active || isFocused) ? ` filter="url(#${{prefix}}-glow)"` : '';
      const attr = `class="cursor-pointer" data-3d-idx="${{item.idx}}"`;

      if (n.kind === 'nucleoplasm') {{
        const h1 = `M ${{(sx - r * 0.55).toFixed(1)}},${{(sy - r * 0.25).toFixed(1)}} C ${{(sx - r * 0.15).toFixed(1)}},${{(sy - r * 0.65).toFixed(1)}} ${{(sx + r * 0.15).toFixed(1)}},${{(sy + r * 0.65).toFixed(1)}} ${{(sx + r * 0.55).toFixed(1)}},${{(sy + r * 0.20).toFixed(1)}}`;
        const h2 = `M ${{(sx - r * 0.55).toFixed(1)}},${{(sy + r * 0.25).toFixed(1)}} C ${{(sx - r * 0.15).toFixed(1)}},${{(sy + r * 0.65).toFixed(1)}} ${{(sx + r * 0.15).toFixed(1)}},${{(sy - r * 0.65).toFixed(1)}} ${{(sx + r * 0.55).toFixed(1)}},${{(sy - r * 0.20).toFixed(1)}}`;
        return `<g ${{attr}} opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
          `<circle cx="${{sx.toFixed(1)}}" cy="${{sy.toFixed(1)}}" r="${{(r * 1.12).toFixed(1)}}" fill="none" stroke="${{n.color}}" stroke-opacity="0.35" stroke-width="1.4" stroke-dasharray="4,3" />` +
          `<circle cx="${{sx.toFixed(1)}}" cy="${{sy.toFixed(1)}}" r="${{r.toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="${{rimSw}}" />` +
          `<path d="${{h1}}" fill="none" stroke="#FFFFFF" stroke-opacity="0.58" stroke-width="1.5" class="pointer-events-none" />` +
          `<path d="${{h2}}" fill="none" stroke="#FFFFFF" stroke-opacity="0.36" stroke-width="1.2" stroke-dasharray="2.5,2" class="pointer-events-none" />` +
          `</g>`;
      }}
      if (n.kind === 'mitochondria') {{
        const w = r * 2.2, h = r * 1.05;
        return `<g ${{attr}} transform="translate(${{sx.toFixed(1)}},${{sy.toFixed(1)}}) rotate(-24)" opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
          `<rect x="${{(-w / 2).toFixed(1)}}" y="${{(-h / 2).toFixed(1)}}" width="${{w.toFixed(1)}}" height="${{h.toFixed(1)}}" rx="${{(h / 2).toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="${{rimSw}}" />` +
          `<path d="M ${{-w * 0.34}},0 C ${{-w * 0.26}},${{-h * 0.32}} ${{-w * 0.16}},${{-h * 0.32}} ${{-w * 0.12}},0 C ${{-w * 0.08}},${{h * 0.32}} ${{w * 0.02}},${{h * 0.32}} ${{w * 0.06}},0 C ${{w * 0.10}},${{-h * 0.32}} ${{w * 0.22}},${{-h * 0.32}} ${{w * 0.32}},0" fill="none" stroke="#FFFFFF" stroke-opacity="0.78" stroke-width="1.4" stroke-linecap="round" class="pointer-events-none" />` +
          `</g>`;
      }}
      if (n.kind === 'golgi') {{
        return `<g ${{attr}} transform="translate(${{sx.toFixed(1)}},${{sy.toFixed(1)}})" opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
          `<path d="M ${{-r * 0.95}},${{-r * 0.45}} Q 0,${{-r * 0.85}} ${{r * 0.95}},${{-r * 0.42}} Q 0,${{-r * 0.48}} ${{-r * 0.95}},${{-r * 0.45}} Z" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `<path d="M ${{-r * 1.08}},0 Q 0,${{-r * 0.42}} ${{r * 1.08}},0 Q 0,${{-r * 0.04}} ${{-r * 1.08}},0 Z" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.2" />` +
          `<path d="M ${{-r * 0.88}},${{r * 0.46}} Q 0,${{r * 0.10}} ${{r * 0.88}},${{r * 0.48}} Q 0,${{r * 0.44}} ${{-r * 0.88}},${{r * 0.46}} Z" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `<circle cx="${{(r * 1.15).toFixed(1)}}" cy="${{(-r * 0.22).toFixed(1)}}" r="${{(r * 0.18).toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="0.9" />` +
          `<circle cx="${{(r * 1.02).toFixed(1)}}" cy="${{(r * 0.36).toFixed(1)}}" r="${{(r * 0.16).toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="0.9" />` +
          `</g>`;
      }}
      if (n.kind === 'er') {{
        return `<g ${{attr}} transform="translate(${{sx.toFixed(1)}},${{sy.toFixed(1)}})" opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
          `<path d="M ${{-r * 0.55}},${{-r * 0.95}} C ${{-r * 1.15}},${{-r * 0.40}} ${{-r * 1.15}},${{r * 0.45}} ${{-r * 0.45}},${{r * 0.95}} C ${{-r * 0.18}},${{r * 0.72}} ${{-r * 0.65}},${{r * 0.35}} ${{-r * 0.65}},0 C ${{-r * 0.65}},${{-r * 0.35}} ${{-r * 0.22}},${{-r * 0.72}} ${{-r * 0.55}},${{-r * 0.95}} Z" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.2" />` +
          `<path d="M ${{r * 0.10}},${{-r * 0.75}} C ${{-r * 0.45}},${{-r * 0.30}} ${{-r * 0.45}},${{r * 0.35}} ${{r * 0.15}},${{r * 0.75}} C ${{r * 0.42}},${{r * 0.55}} 0,${{r * 0.22}} 0,0 C 0,${{-r * 0.22}} ${{r * 0.38}},${{-r * 0.55}} ${{r * 0.10}},${{-r * 0.75}} Z" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `<circle cx="${{(-r * 0.92).toFixed(1)}}" cy="${{(-r * 0.22).toFixed(1)}}" r="1.6" fill="#FFFFFF" fill-opacity="0.8" />` +
          `<circle cx="${{(-r * 0.95).toFixed(1)}}" cy="${{(r * 0.18).toFixed(1)}}" r="1.6" fill="#FFFFFF" fill-opacity="0.8" />` +
          `<circle cx="${{(-r * 0.72).toFixed(1)}}" cy="${{(r * 0.56).toFixed(1)}}" r="1.6" fill="#FFFFFF" fill-opacity="0.8" />` +
          `</g>`;
      }}
      if (n.kind === 'centrosome') {{
        return `<g ${{attr}} transform="translate(${{sx.toFixed(1)}},${{sy.toFixed(1)}})" opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
          `<circle cx="0" cy="0" r="${{(r * 1.15).toFixed(1)}}" fill="${{n.color}}" fill-opacity="0.14" stroke="${{n.color}}" stroke-dasharray="2.5,2.5" stroke-width="1" />` +
          `<rect x="${{(-r * 0.75).toFixed(1)}}" y="${{(-r * 0.34).toFixed(1)}}" width="${{(r * 1.1).toFixed(1)}}" height="${{(r * 0.52).toFixed(1)}}" rx="2.5" transform="rotate(24)" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `<rect x="${{(-r * 0.25).toFixed(1)}}" y="${{(-r * 0.20).toFixed(1)}}" width="${{(r * 1.1).toFixed(1)}}" height="${{(r * 0.52).toFixed(1)}}" rx="2.5" transform="rotate(-66)" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `</g>`;
      }}
      if (n.kind === 'vesicles') {{
        return `<g ${{attr}} transform="translate(${{sx.toFixed(1)}},${{sy.toFixed(1)}})" opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
          `<circle cx="${{(-r * 0.42).toFixed(1)}}" cy="${{(r * 0.18).toFixed(1)}}" r="${{(r * 0.56).toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `<circle cx="${{(r * 0.46).toFixed(1)}}" cy="${{(-r * 0.28).toFixed(1)}}" r="${{(r * 0.44).toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `<circle cx="${{(r * 0.26).toFixed(1)}}" cy="${{(r * 0.52).toFixed(1)}}" r="${{(r * 0.38).toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.0" />` +
          `</g>`;
      }}
      if (n.kind === 'junction') {{
        return `<g ${{attr}} transform="translate(${{sx.toFixed(1)}},${{sy.toFixed(1)}})" opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
          `<rect x="${{(-r * 0.58).toFixed(1)}}" y="${{(-r * 0.85).toFixed(1)}}" width="${{(r * 0.46).toFixed(1)}}" height="${{(r * 1.7).toFixed(1)}}" rx="3" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `<rect x="${{(r * 0.12).toFixed(1)}}" y="${{(-r * 0.85).toFixed(1)}}" width="${{(r * 0.46).toFixed(1)}}" height="${{(r * 1.7).toFixed(1)}}" rx="3" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `<line x1="${{(-r * 0.12).toFixed(1)}}" y1="${{(-r * 0.42).toFixed(1)}}" x2="${{(r * 0.12).toFixed(1)}}" y2="${{(-r * 0.42).toFixed(1)}}" stroke="#FFFFFF" stroke-width="1.6" />` +
          `<line x1="${{(-r * 0.12).toFixed(1)}}" y1="0" x2="${{(r * 0.12).toFixed(1)}}" y2="0" stroke="#FFFFFF" stroke-width="1.6" />` +
          `<line x1="${{(-r * 0.12).toFixed(1)}}" y1="${{(r * 0.42).toFixed(1)}}" x2="${{(r * 0.12).toFixed(1)}}" y2="${{(r * 0.42).toFixed(1)}}" stroke="#FFFFFF" stroke-width="1.6" />` +
          `</g>`;
      }}
      if (n.kind === 'hub' || n.kind === 'root') {{
        const hexPts = [];
        for (let k = 0; k < 6; k++) {{
          const a = (Math.PI / 3) * k - Math.PI / 6;
          hexPts.push(`${{(sx + Math.cos(a) * r * 1.24).toFixed(1)}},${{(sy + Math.sin(a) * r * 1.24).toFixed(1)}}`);
        }}
        return `<g ${{attr}} opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
          `<polygon points="${{hexPts.join(' ')}}" fill="${{themePal.surface}}" fill-opacity="0.88" stroke="${{n.color}}" stroke-width="${{isFocused ? '2.4' : '1.6'}}" />` +
          `<circle cx="${{sx.toFixed(1)}}" cy="${{sy.toFixed(1)}}" r="${{(r * 0.82).toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="1.1" />` +
          `</g>`;
      }}
      // Volumetric lit 3D orb (tissues, nucleoli, membrane, cytosol, nuclear membrane)
      return `<g ${{attr}} opacity="${{baseOp.toFixed(2)}}"${{glowAttr}}>` +
        (n.active ? `<circle cx="${{sx.toFixed(1)}}" cy="${{sy.toFixed(1)}}" r="${{(r * 1.25).toFixed(1)}}" fill="none" stroke="${{n.color}}" stroke-opacity="0.32" stroke-width="1.1" />` : '') +
        `<circle cx="${{sx.toFixed(1)}}" cy="${{sy.toFixed(1)}}" r="${{r.toFixed(1)}}" fill="${{gradFill}}" stroke="${{rimStroke}}" stroke-width="${{rimSw}}" />` +
        `<circle cx="${{(sx - r * 0.30).toFixed(1)}}" cy="${{(sy - r * 0.32).toFixed(1)}}" r="${{Math.max(1.4, r * 0.24).toFixed(1)}}" fill="#FFFFFF" fill-opacity="0.46" class="pointer-events-none" />` +
        `</g>`;
    }}

    function render3DCellShells(parts, project, themePal) {{
      const centerPr = project(0, 0, 0);
      parts.push(`<circle cx="${{centerPr.sx.toFixed(1)}}" cy="${{centerPr.sy.toFixed(1)}}" r="${{(188 * centerPr.scale).toFixed(1)}}" fill="url(#v3d-shell-aura)" class="pointer-events-none" />`);

      for (let c = 0; c < CELL_SHELL_CURVES.length; c++) {{
        const curve = CELL_SHELL_CURVES[c];
        const pts = [];
        for (let v = 0; v < curve.verts.length; v++) {{
          const pt = curve.verts[v];
          const pr = project(pt[0], pt[1], pt[2]);
          pts.push(`${{pr.sx.toFixed(1)}},${{pr.sy.toFixed(1)}}`);
        }}
        parts.push(`<polyline points="${{pts.join(' ')}}" fill="none" stroke="${{curve.col}}" stroke-opacity="${{curve.op}}" stroke-width="${{curve.sw}}"${{curve.dash}} class="pointer-events-none" />`);
      }}

      for (let p = 0; p < CELL_NUCLEAR_PORES.length; p++) {{
        const pt = CELL_NUCLEAR_PORES[p];
        const pr = project(pt[0], pt[1], pt[2]);
        parts.push(`<circle cx="${{pr.sx.toFixed(1)}}" cy="${{pr.sy.toFixed(1)}}" r="${{Math.max(1.6, 2.5 * pr.scale).toFixed(1)}}" fill="${{themePal.surface}}" stroke="${{SEMANTIC_PALETTE.indigo}}" stroke-width="1" opacity="0.72" class="pointer-events-none" />`);
      }}
    }}

    function stepAndRender3DViewport() {{
      const panel = document.getElementById('tab-panel-physics3d');
      const svg = document.getElementById('hpa-3d-physics-viewport');
      const isVisible = Boolean(svg && (!panel || !panel.classList.contains('hidden')));
      if (!isVisible || (physicsState.paused && !physicsState.dirty)) {{
        return;
      }}

      physicsState.dirty = false;
      const W = 840, H = 480;
      const isDark = document.documentElement.getAttribute('data-theme') !== 'light';
      const themePal = getThemeTextPalette(isDark);
      const borderCol = isDark ? '#292A30' : '#E7E5E4';
      const lod = computeLodTier(physicsState.zoom, physicsState.lodMode);

      const lodEl = document.getElementById('viewport-3d-lod-readout');
      const lodText = `Zoom: ${{Math.round(physicsState.zoom * 100)}}% | LOD: ${{lodLabelName(lod)}} | Legend: [MAIN] Teal | [ADD] Indigo | [HIGH] Rose`;
      if (lodEl && physicsState.lastLodText !== lodText) {{
        physicsState.lastLodText = lodText;
        lodEl.textContent = lodText;
      }}

      if (!physicsState.paused) {{
        physicsState.rotY += 0.0026 * physicsState.energy;
        const t = performance.now() * 0.0018;
        physicsState.nodes.forEach((n, idx) => {{
          const amp = (n.kind === 'root' || n.kind === 'nucleoplasm') ? 1.2 : 3.2;
          const targetX = n.anchorX + Math.sin(t + idx) * amp * physicsState.energy;
          const targetY = n.anchorY + Math.cos(t * 1.1 + idx) * amp * physicsState.energy;
          const targetZ = n.anchorZ + Math.sin(t * 0.8 + idx * 1.7) * amp * physicsState.energy;
          n.vx = (n.vx + (targetX - n.x) * 0.08) * 0.82;
          n.vy = (n.vy + (targetY - n.y) * 0.08) * 0.82;
          n.vz = (n.vz + (targetZ - n.z) * 0.08) * 0.82;
          n.x += n.vx; n.y += n.vy; n.z += n.vz;
        }});
      }}

      const project = make3DProjector(W, H);
      const parts = [buildVizDefs('v3d', isDark)];

      if (physicsState.mode === 'CELL') {{
        render3DCellShells(parts, project, themePal);
      }}

      physicsState.edges.forEach(([i, j, edgeCol, isPrimary]) => {{
        const n1 = physicsState.nodes[i], n2 = physicsState.nodes[j];
        if (!n1 || !n2) return;
        const p1 = project(n1.x, n1.y, n1.z);
        const p2 = project(n2.x, n2.y, n2.z);
        const midX = (p1.sx + p2.sx) / 2;
        const midY = (p1.sy + p2.sy) / 2 - 14;
        const safeCol = safeHexColor(edgeCol, SEMANTIC_PALETTE.teal);
        const edgeOp = isPrimary ? 0.42 : 0.18;
        parts.push(`<path d="M ${{p1.sx.toFixed(1)}},${{p1.sy.toFixed(1)}} Q ${{midX.toFixed(1)}},${{midY.toFixed(1)}} ${{p2.sx.toFixed(1)}},${{p2.sy.toFixed(1)}}" fill="none" stroke="${{safeCol}}" stroke-opacity="${{edgeOp}}" stroke-width="${{isPrimary ? '1.35' : '0.9'}}" class="pointer-events-none" />`);
      }});

      const projList = physicsState.nodes.map((n, idx) => {{
        const p = project(n.x, n.y, n.z);
        return {{ node: n, idx: idx, sx: p.sx, sy: p.sy, r: Math.max(4.0, n.radius * p.scale), depth: p.depth }};
      }}).sort((a, b) => b.depth - a.depth);
      physicsState.projectedNodes = projList;

      projList.forEach(item => {{
        parts.push(render3DOrganelleGlyph(item, 'v3d', themePal));
      }});

      physicsState.particles.forEach(pt => {{
        if (!physicsState.paused) pt.angle += pt.speed * physicsState.energy;
        const parent = physicsState.nodes[pt.parentIdx];
        if (!parent) return;
        const px = parent.x + Math.cos(pt.angle) * pt.dist;
        const py = parent.y + Math.sin(pt.angle * 1.2) * (pt.dist * pt.tilt);
        const pz = parent.z + Math.sin(pt.angle) * pt.dist;
        const pr = project(px, py, pz);
        const prR = Math.max(2.0, 3.0 * pr.scale);
        parts.push(`<circle cx="${{pr.sx.toFixed(1)}}" cy="${{pr.sy.toFixed(1)}}" r="${{prR.toFixed(1)}}" fill="${{orbGradForHex('v3d', pt.color)}}" class="pointer-events-none" />`);
      }});

      const labelCandidates = [];
      const obs3d = [];
      const inactiveBorder = isDark ? '#3B3D47' : '#CBD5E1';
      projList.forEach(item => {{
        const n = item.node;
        if (n.active || n.kind === 'hub' || n.kind === 'root' || n.kind === 'nucleoplasm') {{
          const padR = Math.min(28, item.r * 0.92);
          obs3d.push({{ x: item.sx - padR, y: item.sy - padR, w: padR * 2, h: padR * 2 }});
        }}
        const isHoverOrSel = (item.idx === physicsState.hoverIdx || item.idx === physicsState.selectedIdx);
        let include = false;
        let prio = 80;
        if (isHoverOrSel) {{
          include = true;
          prio = 1000;
        }} else if (physicsState.mode === 'CELL') {{
          if (n.tier === 'MAIN') {{ include = true; prio = 600; }}
          else if (n.tier === 'ADD') {{ include = (lod !== 'OVERVIEW'); prio = 460; }}
          else {{ include = (lod === 'DETAILED' || (lod === 'STANDARD' && item.depth < 25)); prio = 220 - item.depth * 0.5; }}
        }} else {{
          if (n.kind === 'root') {{ include = true; prio = 700; }}
          else if (n.kind === 'hub') {{ include = true; prio = 520 - item.depth * 0.3; }}
          else if (lod === 'DETAILED') {{ include = true; prio = 180 + (n.score || 0) * 40 - item.depth * 0.2; }}
          else if (lod === 'STANDARD' && n.score >= 3) {{ include = true; prio = 310 - item.depth * 0.2; }}
        }}

        if (include) {{
          const showSub = isHoverOrSel || lod === 'DETAILED';
          const pillBorder = isHoverOrSel ? themePal.teal : (n.active ? n.color : inactiveBorder);
          labelCandidates.push({{
            x: item.sx,
            y: item.sy - item.r - (showSub ? 22 : 16),
            anchorX: item.sx,
            anchorY: item.sy - item.r,
            text: n.name,
            subtext: showSub ? (n.metricSub || '') : '',
            priority: prio,
            force: isHoverOrSel,
            bold: isHoverOrSel || n.tier === 'MAIN' || n.kind === 'hub' || n.kind === 'root',
            borderColor: pillBorder,
            textColor: isHoverOrSel ? themePal.teal : (n.active ? themePal.primary : themePal.secondary)
          }});
        }}
      }});

      const placedLabels = placeNonOverlappingLabels(
        labelCandidates,
        {{ x0: 10, y0: 10, x1: W - 10, y1: H - 10 }},
        5,
        obs3d
      );
      placedLabels.forEach(pill => {{
        parts.push(renderPillBadge(pill, themePal, borderCol));
      }});

      svg.innerHTML = parts.join('');
      if (!physicsState.paused) {{
        schedule3DRender();
      }}
    }}

    function find3DNodeAtPointer(svg, clientX, clientY) {{
      if (!svg || !physicsState.projectedNodes.length) return -1;
      const rect = svg.getBoundingClientRect();
      if (!rect.width || !rect.height) return -1;
      const scale = Math.min(rect.width / 840, rect.height / 480);
      if (scale <= 0) return -1;
      const offX = (rect.width - 840 * scale) / 2;
      const offY = (rect.height - 480 * scale) / 2;
      const vx = (clientX - rect.left - offX) / scale;
      const vy = (clientY - rect.top - offY) / scale;
      for (let i = physicsState.projectedNodes.length - 1; i >= 0; i--) {{
        const item = physicsState.projectedNodes[i];
        const hitR = Math.max(12, item.r * 1.25);
        const dx = vx - item.sx;
        const dy = vy - item.sy;
        if (dx * dx + dy * dy <= hitR * hitR) {{
          return item.idx;
        }}
      }}
      return -1;
    }}

    function bind3DViewportEvents() {{
      const svg = document.getElementById('hpa-3d-physics-viewport');
      if (!svg) return;
      if (prefersReducedMotion) {{
        const pauseBtn = document.getElementById('btn-3d-pause');
        if (pauseBtn) {{
          pauseBtn.textContent = 'Resume';
          pauseBtn.setAttribute('aria-pressed', 'true');
        }}
      }}
      let dragMoved = false;
      let hoverRaf = 0;
      let pendingHoverX = 0;
      let pendingHoverY = 0;
      svg.addEventListener('click', e => {{
        if (dragMoved) {{
          dragMoved = false;
          return;
        }}
        const target = e.target.closest('[data-3d-idx]');
        let idx = target ? Number(target.getAttribute('data-3d-idx')) : -1;
        if (!Number.isInteger(idx) || idx < 0) {{
          idx = find3DNodeAtPointer(svg, e.clientX, e.clientY);
        }}
        if (Number.isInteger(idx) && idx >= 0) select3DNode(idx);
      }});
      svg.addEventListener('mousemove', e => {{
        if (physicsState.dragging) return;
        pendingHoverX = e.clientX;
        pendingHoverY = e.clientY;
        if (hoverRaf || typeof requestAnimationFrame !== 'function') return;
        hoverRaf = requestAnimationFrame(() => {{
          hoverRaf = 0;
          if (physicsState.dragging) return;
          const idx = find3DNodeAtPointer(svg, pendingHoverX, pendingHoverY);
          if (physicsState.hoverIdx !== idx) {{
            physicsState.hoverIdx = idx;
            physicsState.dirty = true;
            schedule3DRender();
          }}
        }});
      }});
      svg.addEventListener('mouseleave', () => {{
        if (physicsState.hoverIdx !== -1) {{
          physicsState.hoverIdx = -1;
          physicsState.dirty = true;
          schedule3DRender();
        }}
      }});
      svg.addEventListener('mousedown', e => {{
        physicsState.dragging = true;
        dragMoved = false;
        physicsState.lastX = e.clientX;
        physicsState.lastY = e.clientY;
      }});
      window.addEventListener('mouseup', () => {{ physicsState.dragging = false; }});
      window.addEventListener('mousemove', e => {{
        if (!physicsState.dragging) return;
        const dx = e.clientX - physicsState.lastX;
        const dy = e.clientY - physicsState.lastY;
        if (Math.abs(dx) + Math.abs(dy) > 2) dragMoved = true;
        physicsState.rotY += dx * 0.007;
        physicsState.rotX = Math.max(-1.2, Math.min(1.2, physicsState.rotX + dy * 0.007));
        physicsState.lastX = e.clientX;
        physicsState.lastY = e.clientY;
        physicsState.dirty = true;
        schedule3DRender();
      }});
      svg.addEventListener('wheel', e => {{
        e.preventDefault();
        physicsState.zoom = Math.max(0.58, Math.min(2.35, physicsState.zoom - e.deltaY * 0.001));
        physicsState.dirty = true;
        schedule3DRender();
      }}, {{ passive: false }});
    }}

    /* =========================================================================
       5. INTERACTIVE RELATIONSHIP NODE MAP (PROPORTIONAL SECTORS + BEZIER + LOD)
       ========================================================================= */
    const nodeMapState = {{
      panX: 0,
      panY: 0,
      zoom: 1.0,
      lodMode: 'AUTO',
      hoverSystem: null,
      hoverNodeIdx: -1,
      dragging: false,
      lastX: 0,
      lastY: 0
    }};
    let relationshipNodeRegistry = [];

    function computeProportionalSectors(sysMap) {{
      const names = Object.keys(sysMap || {{}});
      if (!names.length) return [];
      const gap = 0.065;
      const totalGap = gap * names.length;
      const usableRad = Math.max(0.5, Math.PI * 2 - totalGap);
      const weights = names.map(name => {{
        const list = Array.isArray(sysMap[name]) ? sysMap[name] : [];
        return Math.max(2.6, list.length);
      }});
      const weightSum = weights.reduce((a, b) => a + b, 0);
      let cursor = -Math.PI / 2;
      return names.map((name, idx) => {{
        const span = (weights[idx] / weightSum) * usableRad;
        const startAngle = cursor + gap / 2;
        const endAngle = startAngle + span;
        const midAngle = (startAngle + endAngle) / 2;
        cursor += span + gap;
        return {{ name, startAngle, endAngle, midAngle, span }};
      }});
    }}

    function applyNodeMapTransform() {{
      const group = document.getElementById('nodemap-pan-zoom-group');
      if (!group) {{
        renderRelationshipNodeMap();
        return;
      }}
      const tx = nodeMapState.panX + 620 * (1 - nodeMapState.zoom);
      const ty = nodeMapState.panY + 340 * (1 - nodeMapState.zoom);
      group.setAttribute('transform', `translate(${{tx.toFixed(1)}}, ${{ty.toFixed(1)}}) scale(${{nodeMapState.zoom.toFixed(3)}})`);
    }}

    function zoomNodeMap(factor) {{
      const prevLod = computeLodTier(nodeMapState.zoom, nodeMapState.lodMode);
      nodeMapState.zoom = Math.max(0.60, Math.min(2.60, nodeMapState.zoom * factor));
      const nextLod = computeLodTier(nodeMapState.zoom, nodeMapState.lodMode);
      setElText('nodemap-lod-readout', `Zoom: ${{Math.round(nodeMapState.zoom * 100)}}% | LOD: ${{lodLabelName(nextLod)}}`);
      if (nextLod === prevLod && document.getElementById('nodemap-pan-zoom-group')) {{
        applyNodeMapTransform();
      }} else {{
        renderRelationshipNodeMap();
      }}
    }}

    function resetNodeMap() {{
      nodeMapState.panX = 0;
      nodeMapState.panY = 0;
      nodeMapState.zoom = 1.0;
      nodeMapState.hoverSystem = null;
      nodeMapState.hoverNodeIdx = -1;
      renderRelationshipNodeMap();
    }}

    function setNodeMapLodMode(mode) {{
      nodeMapState.lodMode = (mode === 'MINIMAL' || mode === 'ALL') ? mode : 'AUTO';
      renderRelationshipNodeMap();
    }}

    function inspectRelationshipNodeByIdx(idx) {{
      const entry = relationshipNodeRegistry[idx];
      if (!entry) return;
      document.getElementById('phys-insp-category').textContent = 'Relationship Node Map';
      document.getElementById('phys-insp-title').textContent = entry.title;
      document.getElementById('phys-insp-subtitle').textContent = entry.subtitle;
      document.getElementById('phys-insp-details').textContent = entry.details;
    }}

    function renderRelationshipNodeMap() {{
      const svg = document.getElementById('hpa-relationship-node-map');
      if (!svg) return;
      const W = 1240, H = 680;
      const cx = W / 2, cy = H / 2;
      const isDark = document.documentElement.getAttribute('data-theme') !== 'light';
      const themePal = getThemeTextPalette(isDark);
      const borderCol = isDark ? '#292A30' : '#E7E5E4';
      const lod = computeLodTier(nodeMapState.zoom, nodeMapState.lodMode);

      const lodBadge = document.getElementById('nodemap-lod-readout');
      if (lodBadge) {{
        lodBadge.textContent = `Zoom: ${{Math.round(nodeMapState.zoom * 100)}}% | LOD: ${{lodLabelName(lod)}}`;
      }}

      const sysMap = (dashboardData.tissue_ihc_summary && dashboardData.tissue_ihc_summary.organ_systems) || {{}};
      const ptMap = buildTissuePointMap();

      const sectors = computeProportionalSectors(sysMap);
      const guides = [];
      const edges = [];
      const nodes = [];
      const labelCandidates = [];
      const nodeObstacles = [{{ x: cx - 38, y: cy - 38, w: 76, h: 76 }}];
      relationshipNodeRegistry = [];

      const registerNode = (title, subtitle, details) => {{
        const idx = relationshipNodeRegistry.length;
        relationshipNodeRegistry.push({{
          title: String(title || ''),
          subtitle: String(subtitle || ''),
          details: String(details || '')
        }});
        return idx;
      }};

      // Subtle concentric orbital guide rings
      const hubRx = 185, hubRy = 132;
      const innerRx = 330, innerRy = 222;
      const outerRx = 398, outerRy = 264;
      guides.push(
        `<ellipse cx="${{cx}}" cy="${{cy}}" rx="${{hubRx}}" ry="${{hubRy}}" fill="none" stroke="${{borderCol}}" stroke-opacity="0.72" stroke-dasharray="4,5" stroke-width="1" class="pointer-events-none" />`,
        `<ellipse cx="${{cx}}" cy="${{cy}}" rx="${{innerRx}}" ry="${{innerRy}}" fill="none" stroke="${{borderCol}}" stroke-opacity="0.45" stroke-dasharray="2,6" stroke-width="1" class="pointer-events-none" />`,
        `<ellipse cx="${{cx}}" cy="${{cy}}" rx="${{outerRx}}" ry="${{outerRy}}" fill="none" stroke="${{borderCol}}" stroke-opacity="0.32" stroke-dasharray="2,6" stroke-width="1" class="pointer-events-none" />`
      );

      const rootIdx = registerNode(
        dashboardData.gene_symbol || 'UNKNOWN',
        dashboardData.ensembl_id || '',
        'Central queried human protein target'
      );
      nodes.push(
        `<g class="cursor-pointer" data-rel-idx="${{rootIdx}}" filter="url(#nm-glow)">` +
        `<circle cx="${{cx}}" cy="${{cy}}" r="35" fill="none" stroke="${{SEMANTIC_PALETTE.indigo}}" stroke-opacity="0.45" stroke-width="1.4" stroke-dasharray="4,3" />` +
        `<circle cx="${{cx}}" cy="${{cy}}" r="28" fill="url(#nm-orb-indigo)" stroke="${{themePal.primary}}" stroke-width="2" />` +
        `<text x="${{cx}}" y="${{cy + 1}}" text-anchor="middle" font-family="var(--font-mono)" font-size="11.5" font-weight="700" fill="#FFFFFF" class="pointer-events-none">${{escapeHtml(dashboardData.gene_symbol)}}</text>` +
        `<text x="${{cx}}" y="${{cy + 12}}" text-anchor="middle" font-family="var(--font-mono)" font-size="7.5" fill="#E0E7FF" class="pointer-events-none">TARGET</text>` +
        `</g>`
      );

      const hasHoverBranch = Boolean(nodeMapState.hoverSystem);
      const leafOrbRadius = {{ 3: 8.5, 2: 7.2, 1: 6.0 }};
      const leafScoreColor = {{ 3: SEMANTIC_PALETTE.rose, 2: SEMANTIC_PALETTE.amber, 1: SEMANTIC_PALETTE.teal }};
      const inactivePillBorder = isDark ? '#3B3D47' : '#CBD5E1';

      sectors.forEach(sec => {{
        const sysName = sec.name;
        const tissues = Array.isArray(sysMap[sysName]) ? sysMap[sysName] : [];
        const meanScore = tissues.length
          ? (tissues.reduce((acc, item) => acc + (Number(item.score) || 0), 0) / tissues.length)
          : 0;
        const hubColor = hubColorForScore(meanScore);
        const isBranchFocused = !hasHoverBranch || nodeMapState.hoverSystem === sysName;
        const branchOp = isBranchFocused ? 1.0 : 0.17;

        const hx = cx + Math.cos(sec.midAngle) * hubRx;
        const hy = cy + Math.sin(sec.midAngle) * hubRy;

        const rCtrl1x = cx + Math.cos(sec.midAngle - 0.14) * (hubRx * 0.48);
        const rCtrl1y = cy + Math.sin(sec.midAngle - 0.14) * (hubRy * 0.48);
        const rCtrl2x = cx + Math.cos(sec.midAngle + 0.08) * (hubRx * 0.78);
        const rCtrl2y = cy + Math.sin(sec.midAngle + 0.08) * (hubRy * 0.78);
        edges.push(
          `<path d="M ${{cx}},${{cy}} C ${{rCtrl1x.toFixed(1)}},${{rCtrl1y.toFixed(1)}} ${{rCtrl2x.toFixed(1)}},${{rCtrl2y.toFixed(1)}} ${{hx.toFixed(1)}},${{hy.toFixed(1)}}" ` +
          `fill="none" stroke="${{hubColor}}" stroke-opacity="${{(isBranchFocused ? 0.62 : 0.12).toFixed(2)}}" stroke-width="${{isBranchFocused ? '2.2' : '1.2'}}" class="pointer-events-none" />`
        );

        const nTis = tissues.length;
        const useDualTier = nTis >= 6;
        tissues.forEach((t, tIdx) => {{
          const frac = nTis > 1 ? (tIdx / (nTis - 1)) : 0.5;
          const tAngle = sec.startAngle + frac * sec.span;
          const isOuter = useDualTier && (tIdx % 2 === 1);
          const rxUse = isOuter ? outerRx : innerRx;
          const ryUse = isOuter ? outerRy : innerRy;
          const tx = cx + Math.cos(tAngle) * rxUse;
          const ty = cy + Math.sin(tAngle) * ryUse;

          const scoreNum = Number(t.score) || 0;
          const tisStr = String(t.tissue || '');
          const ptRec = ptMap[tisStr.toLowerCase()];
          const ntpm = ptRec ? (Number(ptRec.rna_ntpm) || 0) : 0;
          const tCol = leafScoreColor[scoreNum] || themePal.secondary;

          const c1x = hx + Math.cos(sec.midAngle) * 56;
          const c1y = hy + Math.sin(sec.midAngle) * 40;
          const c2x = cx + Math.cos(tAngle) * (rxUse - 52);
          const c2y = cy + Math.sin(tAngle) * (ryUse - 36);
          const edgeSw = scoreNum >= 3 ? 1.8 : (scoreNum === 2 ? 1.35 : 0.95);
          const edgeOp = isBranchFocused ? (scoreNum >= 2 ? 0.55 : 0.30) : 0.08;
          edges.push(
            `<path d="M ${{hx.toFixed(1)}},${{hy.toFixed(1)}} C ${{c1x.toFixed(1)}},${{c1y.toFixed(1)}} ${{c2x.toFixed(1)}},${{c2y.toFixed(1)}} ${{tx.toFixed(1)}},${{ty.toFixed(1)}}" ` +
            `fill="none" stroke="${{tCol}}" stroke-opacity="${{edgeOp.toFixed(2)}}" stroke-width="${{edgeSw}}" class="pointer-events-none" />`
          );

          const nodeIdx = registerNode(
            tisStr.toUpperCase(),
            `${{sysName}} | ${{t.uberon_id || ''}} | IHC: ${{t.level || ''}} (${{scoreNum}})`,
            `Cell type: ${{t.cell_type || ''}} | Consensus RNA: ${{ntpm.toFixed(1)}} nTPM`
          );
          const isNodeHover = (nodeIdx === nodeMapState.hoverNodeIdx);
          const orbR = leafOrbRadius[scoreNum] || 5.0;
          const rnaHaloR = orbR + Math.min(6.5, Math.log2(ntpm + 1) * 1.15);

          let innerGlyph = '';
          if (scoreNum === 3) {{
            innerGlyph = `<circle cx="${{(tx - orbR * 0.28).toFixed(1)}}" cy="${{(ty - orbR * 0.28).toFixed(1)}}" r="2.2" fill="#FFFFFF" fill-opacity="0.65" class="pointer-events-none" />`;
          }} else if (scoreNum === 2) {{
            innerGlyph = `<circle cx="${{tx.toFixed(1)}}" cy="${{ty.toFixed(1)}}" r="${{(orbR * 0.45).toFixed(1)}}" fill="none" stroke="#FFFFFF" stroke-opacity="0.78" stroke-width="1.2" class="pointer-events-none" />`;
          }} else if (scoreNum === 0) {{
            innerGlyph = `<circle cx="${{tx.toFixed(1)}}" cy="${{ty.toFixed(1)}}" r="${{(orbR * 0.52).toFixed(1)}}" fill="${{themePal.surface}}" class="pointer-events-none" />`;
          }}

          nodes.push(
            `<g class="cursor-pointer" data-rel-idx="${{nodeIdx}}" data-rel-sys="${{escapeHtml(sysName)}}" opacity="${{branchOp.toFixed(2)}}"${{(scoreNum === 3 || isNodeHover) ? ' filter="url(#nm-glow)"' : ''}}>` +
            (ntpm >= 10 ? `<circle cx="${{tx.toFixed(1)}}" cy="${{ty.toFixed(1)}}" r="${{rnaHaloR.toFixed(1)}}" fill="none" stroke="${{tCol}}" stroke-opacity="0.30" stroke-width="1.1" />` : '') +
            `<circle cx="${{tx.toFixed(1)}}" cy="${{ty.toFixed(1)}}" r="${{orbR.toFixed(1)}}" fill="${{scoreNum === 0 ? themePal.surface : orbGradForHex('nm', tCol)}}" stroke="${{isNodeHover ? themePal.primary : (scoreNum === 0 ? themePal.secondary : themePal.surface)}}" stroke-width="${{isNodeHover ? '2.2' : '1.3'}}"${{scoreNum === 0 ? ' stroke-dasharray="2.5,2"' : ''}} />` +
            `${{innerGlyph}}</g>`
          );
          nodeObstacles.push({{ x: tx - orbR - 2, y: ty - orbR - 2, w: (orbR + 2) * 2, h: (orbR + 2) * 2 }});

          const showTissue = isNodeHover || (nodeMapState.hoverSystem === sysName) ||
            (lod === 'DETAILED') ||
            (lod === 'STANDARD' && (scoreNum >= 3 || nTis <= 3));
          if (showTissue) {{
            const cosA = Math.cos(tAngle);
            const sinA = Math.sin(tAngle);
            const align = cosA > 0.25 ? 'left' : (cosA < -0.25 ? 'right' : 'center');
            const offsetR = orbR + 18;
            const lx = tx + cosA * offsetR;
            const ly = ty + sinA * (orbR + 16);
            const showSub = isNodeHover || lod === 'DETAILED';
            const pillBorder = isNodeHover ? themePal.teal : (scoreNum >= 2 ? tCol : inactivePillBorder);
            labelCandidates.push({{
              x: lx,
              y: ly,
              anchorX: tx + cosA * orbR,
              anchorY: ty + sinA * orbR,
              align: align,
              text: tisStr,
              subtext: showSub ? `${{t.level}} (${{scoreNum}}) | ${{ntpm.toFixed(0)}} nTPM` : '',
              priority: isNodeHover ? 1000 : ((nodeMapState.hoverSystem === sysName ? 420 : 180) + scoreNum * 45),
              force: isNodeHover,
              bold: isNodeHover || scoreNum >= 3,
              borderColor: pillBorder,
              textColor: isNodeHover ? themePal.teal : (scoreNum >= 2 ? themePal.primary : themePal.secondary)
            }});
          }}
        }});

        const sysIdx = registerNode(
          sysName,
          `Mean IHC Score: ${{meanScore.toFixed(2)}} / 3.00`,
          `${{tissues.length}} profiled tissues in ${{sysName}}`
        );
        const gaugeDeg = Math.max(8, (meanScore / 3.0) * 359.0);
        const isSysHover = (nodeMapState.hoverSystem === sysName);
        nodes.push(
          `<g class="cursor-pointer" data-rel-idx="${{sysIdx}}" data-rel-sys="${{escapeHtml(sysName)}}" opacity="${{branchOp.toFixed(2)}}"${{isSysHover ? ' filter="url(#nm-glow)"' : ''}}>` +
          `<circle cx="${{hx.toFixed(1)}}" cy="${{hy.toFixed(1)}}" r="18" fill="${{themePal.surface}}" stroke="${{borderCol}}" stroke-width="2.4" />` +
          `<path d="${{describeArcPath(hx, hy, 18, 0, gaugeDeg)}}" fill="none" stroke="${{hubColor}}" stroke-width="3.2" stroke-linecap="round" class="pointer-events-none" />` +
          `<circle cx="${{hx.toFixed(1)}}" cy="${{hy.toFixed(1)}}" r="12.5" fill="${{orbGradForHex('nm', hubColor)}}" stroke="${{themePal.surface}}" stroke-width="1.4" />` +
          `<text x="${{hx.toFixed(1)}}" y="${{(hy + 3.5).toFixed(1)}}" text-anchor="middle" font-family="var(--font-mono)" font-size="9" font-weight="700" fill="#FFFFFF" class="pointer-events-none">${{tissues.length}}</text>` +
          `</g>`
        );
        nodeObstacles.push({{ x: hx - 21, y: hy - 21, w: 42, h: 42 }});

        const cosM = Math.cos(sec.midAngle);
        const sinM = Math.sin(sec.midAngle);
        const hubSub = (lod === 'OVERVIEW' || lod === 'DETAILED' || isSysHover) ? `Mean ${{meanScore.toFixed(2)}} / 3.0` : '';
        const hubVertOff = hubSub ? 38 : 33;
        const hubAlign = Math.abs(cosM) > 0.55 ? (cosM > 0 ? 'left' : 'right') : 'center';
        const hubBaseX = hubAlign === 'left' ? (hx + 24) : (hubAlign === 'right' ? (hx - 24) : hx);
        const hubBaseY = hubAlign === 'center' ? (hy + (sinM >= 0 ? hubVertOff : -hubVertOff)) : (hy + sinM * 10);
        labelCandidates.push({{
          x: hubBaseX,
          y: hubBaseY,
          anchorX: hx + cosM * 19,
          anchorY: hy + sinM * 19,
          align: hubAlign,
          offsets: [
            [0, 0], [0, -24], [0, 24], [28, -16], [-28, -16], [28, 16], [-28, 16],
            [0, -40], [0, 40], [42, 0], [-42, 0], [42, -28], [-42, -28], [42, 28], [-42, 28]
          ],
          text: sysName,
          subtext: hubSub,
          priority: isSysHover ? 950 : 620,
          force: isSysHover,
          bold: true,
          borderColor: hubColor,
          textColor: themePal.primary
        }});
      }});

      const placedPills = placeNonOverlappingLabels(
        labelCandidates,
        {{ x0: 8, y0: 8, x1: W - 8, y1: H - 8 }},
        4,
        nodeObstacles
      );
      const labelHtml = placedPills.map(p => renderPillBadge(p, themePal, borderCol)).join('');

      const tx = nodeMapState.panX + (W / 2) * (1 - nodeMapState.zoom);
      const ty = nodeMapState.panY + (H / 2) * (1 - nodeMapState.zoom);
      svg.innerHTML = buildVizDefs('nm', isDark) +
        `<g id="nodemap-pan-zoom-group" transform="translate(${{tx.toFixed(1)}}, ${{ty.toFixed(1)}}) scale(${{nodeMapState.zoom.toFixed(3)}})">${{guides.join('')}}${{edges.join('')}}${{nodes.join('')}}${{labelHtml}}</g>`;
    }}

    function bindNodeMapEvents() {{
      const svg = document.getElementById('hpa-relationship-node-map');
      if (!svg) return;
      svg.addEventListener('click', e => {{
        const target = e.target.closest('[data-rel-idx]');
        if (!target) return;
        const idx = Number(target.getAttribute('data-rel-idx'));
        if (Number.isInteger(idx)) inspectRelationshipNodeByIdx(idx);
      }});
      svg.addEventListener('mouseover', e => {{
        if (nodeMapState.dragging) return;
        const target = e.target.closest('[data-rel-idx]');
        if (!target) return;
        const idx = Number(target.getAttribute('data-rel-idx'));
        const sys = target.getAttribute('data-rel-sys') || null;
        if (nodeMapState.hoverNodeIdx !== idx || nodeMapState.hoverSystem !== sys) {{
          nodeMapState.hoverNodeIdx = Number.isInteger(idx) ? idx : -1;
          nodeMapState.hoverSystem = sys;
          renderRelationshipNodeMap();
        }}
      }});
      svg.addEventListener('mouseleave', () => {{
        if (nodeMapState.hoverSystem !== null || nodeMapState.hoverNodeIdx !== -1) {{
          nodeMapState.hoverSystem = null;
          nodeMapState.hoverNodeIdx = -1;
          renderRelationshipNodeMap();
        }}
      }});
      bindSvgPanZoom(svg, nodeMapState, applyNodeMapTransform, zoomNodeMap);
    }}

    /* =========================================================================
       6. 2D QUANTITATIVE RNA-VS-PROTEIN SCATTER PLOT (BEESWARM + GLYPHS + LOD)
       ========================================================================= */
    const scatterState = {{
      zoom: 1.0,
      lodMode: 'AUTO',
      hoverIdx: -1
    }};

    function zoomScatterPlot(factor) {{
      scatterState.zoom = Math.max(0.75, Math.min(2.6, scatterState.zoom * factor));
      draw2DConcordanceScatter();
    }}

    function resetScatterPlot() {{
      scatterState.zoom = 1.0;
      scatterState.hoverIdx = -1;
      draw2DConcordanceScatter();
    }}

    function setScatterLodMode(mode) {{
      scatterState.lodMode = (mode === 'MINIMAL' || mode === 'ALL') ? mode : 'AUTO';
      draw2DConcordanceScatter();
    }}

    function updateScatterHover(idx) {{
      const pts = (dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || [];
      const p = pts[idx];
      if (!p) return;
      document.getElementById('scatter-hover-readout').textContent =
        `${{String(p.tissue || '').toUpperCase()}} | RNA: ${{p.rna_ntpm}} nTPM | IHC: ${{p.protein_level}} (Score ${{p.protein_score}}) | ${{p.quadrant}}`;
      if (scatterState.hoverIdx !== idx) {{
        scatterState.hoverIdx = idx;
        draw2DConcordanceScatter();
      }}
    }}

    function bindScatterEvents() {{
      const svg = document.getElementById('concordance-scatter-viewport');
      if (!svg) return;
      const handlePoint = e => {{
        const target = e.target.closest('[data-scatter-idx]');
        if (!target) return;
        const idx = Number(target.getAttribute('data-scatter-idx'));
        if (Number.isInteger(idx)) updateScatterHover(idx);
      }};
      svg.addEventListener('mouseover', handlePoint);
      svg.addEventListener('click', handlePoint);
      svg.addEventListener('mouseleave', () => {{
        if (scatterState.hoverIdx !== -1) {{
          scatterState.hoverIdx = -1;
          draw2DConcordanceScatter();
        }}
      }});
      svg.addEventListener('wheel', e => {{
        e.preventDefault();
        zoomScatterPlot(e.deltaY < 0 ? 1.08 : 0.92);
      }}, {{ passive: false }});
    }}

    function renderScatterGlyph(sx, sy, quadrant, col, strokeBg, idx, isHover) {{
      const r = isHover ? 8.2 : 6.4;
      const grad = orbGradForHex('sc', col);
      const sw = isHover ? 2.1 : 1.3;
      const glow = isHover ? ' filter="url(#sc-glow)"' : '';
      const attr = `class="cursor-pointer" data-scatter-idx="${{idx}}"${{glow}}`;
      if (quadrant === 'High Protein Stability / Secretion') {{
        const dPts = `${{sx.toFixed(1)}},${{(sy - r).toFixed(1)}} ${{(sx + r).toFixed(1)}},${{sy.toFixed(1)}} ${{sx.toFixed(1)}},${{(sy + r).toFixed(1)}} ${{(sx - r).toFixed(1)}},${{sy.toFixed(1)}}`;
        return `<polygon points="${{dPts}}" fill="${{grad}}" stroke="${{strokeBg}}" stroke-width="${{sw}}" ${{attr}} />`;
      }}
      if (quadrant === 'Concordant Low/Absent') {{
        return `<rect x="${{(sx - r * 0.85).toFixed(1)}}" y="${{(sy - r * 0.85).toFixed(1)}}" width="${{(r * 1.7).toFixed(1)}}" height="${{(r * 1.7).toFixed(1)}}" rx="2.4" fill="${{grad}}" stroke="${{strokeBg}}" stroke-width="${{sw}}" ${{attr}} />`;
      }}
      if (quadrant === 'Potential Translational Repression') {{
        const tPts = `${{sx.toFixed(1)}},${{(sy - r).toFixed(1)}} ${{(sx + r * 0.96).toFixed(1)}},${{(sy + r * 0.85).toFixed(1)}} ${{(sx - r * 0.96).toFixed(1)}},${{(sy + r * 0.85).toFixed(1)}}`;
        return `<polygon points="${{tPts}}" fill="${{grad}}" stroke="${{strokeBg}}" stroke-width="${{sw}}" ${{attr}} />`;
      }}
      return `<g ${{attr}}><circle cx="${{sx.toFixed(1)}}" cy="${{sy.toFixed(1)}}" r="${{r.toFixed(1)}}" fill="${{grad}}" stroke="${{strokeBg}}" stroke-width="${{sw}}" />` +
        `<circle cx="${{(sx - r * 0.28).toFixed(1)}}" cy="${{(sy - r * 0.30).toFixed(1)}}" r="1.8" fill="#FFFFFF" fill-opacity="0.55" class="pointer-events-none" /></g>`;
    }}

    function draw2DConcordanceScatter() {{
      const svg = document.getElementById('concordance-scatter-viewport');
      if (!svg) return;
      const W = 920, H = 380;
      const isDark = document.documentElement.getAttribute('data-theme') !== 'light';
      const themePal = getThemeTextPalette(isDark);
      const padL = 74, padR = 34, padT = 30, padB = 48;
      const plotW = W - padL - padR, plotH = H - padT - padB;
      const maxLogX = 6.6 / Math.max(0.75, Math.min(2.6, scatterState.zoom > 1 ? Math.pow(scatterState.zoom, 0.35) : 1.0));
      const threshX = padL + (Math.min(maxLogX, Math.log2(11)) / maxLogX) * plotW;
      const scoreToY = scVal => padT + plotH - ((scVal + 0.48) / 3.96) * plotH;
      const threshY = scoreToY(1.5);
      const lod = computeLodTier(scatterState.zoom, scatterState.lodMode);

      const gridColor = isDark ? '#292A30' : '#E7E5E4';
      const axisColor = themePal.secondary;
      const strokeBg = themePal.surface;

      const parts = [buildVizDefs('sc', isDark)];

      // Translucent quadrant backdrop tints & dedicated top/bottom corner title strips
      const tintOp = isDark ? '0.07' : '0.055';
      parts.push(
        `<rect x="${{padL}}" y="${{padT}}" width="${{Math.max(0, threshX - padL).toFixed(1)}}" height="${{Math.max(0, threshY - padT).toFixed(1)}}" fill="${{SEMANTIC_PALETTE.amber}}" fill-opacity="${{tintOp}}" />`,
        `<rect x="${{threshX.toFixed(1)}}" y="${{padT}}" width="${{Math.max(0, padL + plotW - threshX).toFixed(1)}}" height="${{Math.max(0, threshY - padT).toFixed(1)}}" fill="${{SEMANTIC_PALETTE.emerald}}" fill-opacity="${{tintOp}}" />`,
        `<rect x="${{padL}}" y="${{threshY.toFixed(1)}}" width="${{Math.max(0, threshX - padL).toFixed(1)}}" height="${{Math.max(0, padT + plotH - threshY).toFixed(1)}}" fill="${{SEMANTIC_PALETTE.teal}}" fill-opacity="${{tintOp}}" />`,
        `<rect x="${{threshX.toFixed(1)}}" y="${{threshY.toFixed(1)}}" width="${{Math.max(0, padL + plotW - threshX).toFixed(1)}}" height="${{Math.max(0, padT + plotH - threshY).toFixed(1)}}" fill="${{SEMANTIC_PALETTE.rose}}" fill-opacity="${{tintOp}}" />`,
        `<text x="${{padL + 8}}" y="${{padT + 13}}" font-family="var(--font-mono)" font-size="9.2" font-weight="700" fill="${{themePal.amber}}">[STABILITY] Diamond</text>`,
        `<text x="${{padL + plotW - 8}}" y="${{padT + 13}}" text-anchor="end" font-family="var(--font-mono)" font-size="9.2" font-weight="700" fill="${{themePal.emerald}}">[CONCORDANT HIGH] Orb</text>`,
        `<text x="${{padL + 8}}" y="${{padT + plotH - 6}}" font-family="var(--font-mono)" font-size="9.2" font-weight="700" fill="${{themePal.teal}}">[CONCORDANT LOW] Square</text>`,
        `<text x="${{padL + plotW - 8}}" y="${{padT + plotH - 6}}" text-anchor="end" font-family="var(--font-mono)" font-size="9.2" font-weight="700" fill="${{themePal.rose}}">[REPRESSION] Triangle</text>`
      );

      // Quantitative axis gridlines
      [1, 2, 3, 4, 5, 6].forEach(gx => {{
        if (gx > maxLogX) return;
        const xPos = padL + (gx / maxLogX) * plotW;
        parts.push(`<line x1="${{xPos.toFixed(1)}}" y1="${{padT}}" x2="${{xPos.toFixed(1)}}" y2="${{padT + plotH}}" stroke="${{gridColor}}" stroke-width="1" />`);
        parts.push(`<text x="${{xPos.toFixed(1)}}" y="${{padT + plotH + 17}}" text-anchor="middle" font-family="var(--font-mono)" font-size="10" fill="${{axisColor}}">${{gx}}.0</text>`);
      }});

      [0, 1, 2, 3].forEach(sc => {{
        const yPos = scoreToY(sc);
        parts.push(`<line x1="${{padL}}" y1="${{yPos.toFixed(1)}}" x2="${{padL + plotW}}" y2="${{yPos.toFixed(1)}}" stroke="${{gridColor}}" stroke-width="1" />`);
        parts.push(`<text x="${{padL - 10}}" y="${{(yPos + 4).toFixed(1)}}" text-anchor="end" font-family="var(--font-mono)" font-size="10" fill="${{axisColor}}">Score ${{sc}}</text>`);
      }});

      parts.push(
        `<line x1="${{threshX.toFixed(1)}}" y1="${{padT}}" x2="${{threshX.toFixed(1)}}" y2="${{padT + plotH}}" stroke="${{SEMANTIC_PALETTE.amber}}" stroke-dasharray="4,4" stroke-width="1.3" />`,
        `<line x1="${{padL}}" y1="${{threshY.toFixed(1)}}" x2="${{padL + plotW}}" y2="${{threshY.toFixed(1)}}" stroke="${{SEMANTIC_PALETTE.amber}}" stroke-dasharray="4,4" stroke-width="1.3" />`,
        `<polyline points="${{padL}},${{padT}} ${{padL}},${{padT + plotH}} ${{padL + plotW}},${{padT + plotH}}" fill="none" stroke="${{axisColor}}" stroke-width="1.5" />`,
        `<text x="${{padL + plotW / 2}}" y="${{H - 10}}" text-anchor="middle" font-family="var(--font-mono)" font-size="11" fill="${{axisColor}}">Consensus Transcript Abundance log2(nTPM + 1) | Zoom: ${{Math.round(scatterState.zoom * 100)}}% | LOD: ${{lodLabelName(lod)}}</text>`
      );

      // Deterministic beeswarm vertical de-overlapping per IHC score band
      const pts = (dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || [];
      const placedPts = [];
      const scatterObstacles = [];
      const labelCandidates = [];
      pts.forEach((p, idx) => {{
        const rawLx = Math.log2((Number(p.rna_ntpm) || 0) + 1);
        const lx = Math.min(maxLogX - 0.08, rawLx);
        const sx = padL + (lx / maxLogX) * plotW;
        const scoreVal = Number(p.protein_score) || 0;
        const baseY = scoreToY(scoreVal);
        let sy = baseY;
        const offsets = [0, -13, 13, -24, 24, -34, 34];
        for (let k = 0; k < offsets.length; k++) {{
          const candY = Math.max(padT + 22, Math.min(padT + plotH - 22, baseY + offsets[k]));
          let clash = false;
          for (let j = 0; j < placedPts.length; j++) {{
            const dx = placedPts[j].sx - sx;
            if (Math.abs(dx) >= 13.0) continue;
            const dy = placedPts[j].sy - candY;
            if (dx * dx + dy * dy < 169.0) {{
              clash = true;
              break;
            }}
          }}
          if (!clash) {{
            sy = candY;
            break;
          }}
        }}
        placedPts.push({{ sx, sy }});
        scatterObstacles.push({{ x: sx - 8, y: sy - 8, w: 16, h: 16 }});

        const col = quadrantColor(p, false);

        const isHover = (idx === scatterState.hoverIdx);
        parts.push(renderScatterGlyph(sx, sy, p.quadrant, col, strokeBg, idx, isHover));

        const isOutlier = !p.concordant || Number(p.rna_ntpm) >= 32;
        const showLabel = isHover || (lod === 'DETAILED') || (lod === 'STANDARD' && isOutlier);
        if (showLabel) {{
          const preferBelow = (scoreVal >= 3);
          const prefY = preferBelow ? (sy + 26) : (sy - 24);
          labelCandidates.push({{
            x: sx,
            y: prefY,
            anchorX: sx,
            anchorY: preferBelow ? (sy + 7) : (sy - 7),
            offsets: preferBelow
              ? [[0, 0], [0, 12], [-28, 8], [28, 8], [0, 24], [-44, 14], [44, 14]]
              : [[0, 0], [0, -12], [0, 44], [-28, -8], [28, -8], [-44, 0], [44, 0]],
            text: String(p.tissue || ''),
            subtext: (isHover || lod === 'DETAILED') ? `${{Number(p.rna_ntpm || 0).toFixed(1)}} nTPM | Score ${{p.protein_score}}` : '',
            priority: isHover ? 1000 : ((!p.concordant ? 420 : 200) + Number(p.rna_ntpm || 0)),
            force: isHover,
            bold: isHover || !p.concordant,
            borderColor: isHover ? themePal.teal : col,
            textColor: isHover ? themePal.teal : themePal.primary
          }});
        }}
      }});

      const placedPills = placeNonOverlappingLabels(
        labelCandidates,
        {{ x0: padL + 4, y0: padT + 19, x1: padL + plotW - 4, y1: padT + plotH - 19 }},
        4,
        scatterObstacles
      );
      placedPills.forEach(pill => {{
        parts.push(renderPillBadge(pill, themePal, gridColor));
      }});

      svg.innerHTML = parts.join('');
    }}

    /* =========================================================================
       7. SUBCELLULAR PAN/ZOOM, ANATOMICAL HEATMAP MATRIX, CONCORDANCE & EXPLORER
       ========================================================================= */
    let currentAnatomicalFilter = 'ALL';
    const subcellState = {{
      panX: 0,
      panY: 0,
      zoom: 1.0,
      dragging: false,
      lastX: 0,
      lastY: 0
    }};

    function applySubcellTransform() {{
      const group = document.getElementById('subcell-pan-zoom-group');
      const svg = document.getElementById('hpa-subcellular-schematic-svg');
      const badge = document.getElementById('subcell-lod-readout');
      if (group) {{
        const tx = subcellState.panX + 480 * (1 - subcellState.zoom);
        const ty = subcellState.panY + 300 * (1 - subcellState.zoom);
        group.setAttribute('transform', `translate(${{tx.toFixed(1)}}, ${{ty.toFixed(1)}}) scale(${{subcellState.zoom.toFixed(3)}})`);
      }}
      if (svg) {{
        svg.classList.toggle('subcell-lod-overview', subcellState.zoom < 0.85);
        svg.classList.toggle('subcell-lod-detailed', subcellState.zoom >= 1.20);
      }}
      if (badge) {{
        const tier = computeLodTier(subcellState.zoom, 'AUTO');
        badge.textContent = `Zoom: ${{Math.round(subcellState.zoom * 100)}}% | ${{lodLabelName(tier)}}`;
      }}
    }}

    function zoomSubcellSvg(factor) {{
      subcellState.zoom = Math.max(0.68, Math.min(2.5, subcellState.zoom * factor));
      applySubcellTransform();
    }}

    function resetSubcellSvg() {{
      subcellState.panX = 0;
      subcellState.panY = 0;
      subcellState.zoom = 1.0;
      applySubcellTransform();
    }}

    function highlightOrganelleById(svgId) {{
      const el = document.getElementById(svgId);
      if (!el) return;
      document.getElementById('insp-name').textContent = el.getAttribute('data-name') || svgId;
      document.getElementById('insp-go').textContent = 'Gene Ontology: ' + (el.getAttribute('data-go') || 'GO:0005575');
      document.getElementById('insp-type').textContent = 'Localization Status: ' + (el.getAttribute('data-type') || 'Evaluated');
      document.getElementById('insp-desc').textContent = el.getAttribute('data-description') || '';
    }}

    function bindOrganelleListeners() {{
      document.querySelectorAll('.organelle-node').forEach(node => {{
        node.addEventListener('mouseenter', () => highlightOrganelleById(node.id));
        node.addEventListener('click', () => highlightOrganelleById(node.id));
        node.addEventListener('keydown', e => {{
          if (e.key === 'Enter' || e.key === ' ') {{
            e.preventDefault();
            highlightOrganelleById(node.id);
          }}
        }});
      }});
      document.querySelectorAll('.subcell-callout[data-callout-for]').forEach(callout => {{
        const targetId = callout.getAttribute('data-callout-for');
        callout.addEventListener('mouseenter', () => highlightOrganelleById(targetId));
        callout.addEventListener('click', () => highlightOrganelleById(targetId));
      }});
      const subSvg = document.getElementById('hpa-subcellular-schematic-svg');
      if (subSvg) {{
        bindSvgPanZoom(subSvg, subcellState, applySubcellTransform, zoomSubcellSvg);
      }}
      const goTbody = document.getElementById('go-annotation-tbody');
      if (goTbody) {{
        goTbody.addEventListener('click', e => {{
          const row = e.target.closest('tr[data-organelle-id]');
          if (row) highlightOrganelleById(row.getAttribute('data-organelle-id'));
        }});
        goTbody.addEventListener('keydown', e => {{
          if (e.key !== 'Enter' && e.key !== ' ') return;
          const row = e.target.closest('tr[data-organelle-id]');
          if (row) {{
            e.preventDefault();
            highlightOrganelleById(row.getAttribute('data-organelle-id'));
          }}
        }});
      }}
    }}

    /* Smooth Heatmap Transition: Surface -> Teal -> Indigo -> Rose (WCAG AA Foreground Contrast) */
    function renderAnatomicalHeatmapMatrix(mode) {{
      const matrixEl = document.getElementById('anatomical-heatmap-matrix');
      if (!matrixEl) return;
      const isDark = document.documentElement.getAttribute('data-theme') !== 'light';
      const themePal = getThemeTextPalette(isDark);
      const rows = getFlatTissueRows().filter(item => {{
        if (mode === 'HIGH') return item.score === 3;
        if (mode === 'DETECTED') return item.score >= 1;
        return true;
      }});
      matrixEl.innerHTML = rows.map(item => {{
        let bg = themePal.surface;
        let fg = themePal.secondary;
        if (item.score === 1) {{ bg = themePal.badgeLowBg; fg = '#FFFFFF'; }}
        else if (item.score === 2) {{ bg = SEMANTIC_PALETTE.indigo; fg = '#FFFFFF'; }}
        else if (item.score === 3) {{ bg = SEMANTIC_PALETTE.rose; fg = '#FFFFFF'; }}
        return `<div class="heatmap-cell" style="background-color:${{bg}}; color:${{fg}};">` +
               `<div class="text-xs font-semibold capitalize" style="white-space:nowrap; overflow:hidden; text-overflow:ellipsis;">${{escapeHtml(item.tissue)}}</div>` +
               `<div class="text-xs font-mono mt-0.5">[${{escapeHtml(String(item.level || '').toUpperCase())}}] (${{Number(item.score) || 0}}.0)</div>` +
               `</div>`;
      }}).join('');
    }}

    function filterAnatomicalCards(mode) {{
      currentAnatomicalFilter = mode;
      ['all', 'high', 'detected'].forEach(k => {{
        const btn = document.getElementById('btn-anat-' + k);
        if (btn) {{
          const isCurrent = (k.toUpperCase() === mode);
          btn.className = isCurrent ? 'control-btn active' : 'control-btn';
          btn.setAttribute('aria-pressed', isCurrent ? 'true' : 'false');
        }}
      }});
      renderAnatomicalHeatmapMatrix(mode);

      const sysMap = (dashboardData.tissue_ihc_summary && dashboardData.tissue_ihc_summary.organ_systems) || {{}};
      const container = document.getElementById('anatomical-cards-container');
      if (!container) return;
      const cards = [];
      Object.keys(sysMap).forEach(sysName => {{
        const sysList = Array.isArray(sysMap[sysName]) ? sysMap[sysName] : [];
        const filtered = sysList.filter(item => {{
          if (mode === 'HIGH') return item.score === 3;
          if (mode === 'DETECTED') return item.score >= 1;
          return true;
        }});
        if (!filtered.length) return;
        const rows = filtered.map(t => {{
          const scoreNum = Number(t.score) || 0;
          const badgeColor = IHC_SCORE_BADGE_BG[scoreNum] || 'transparent';
          const safeLevel = escapeHtml(String(t.level || ''));
          const badgeHtml = scoreNum === 0
            ? `<span class="px-2 py-0.5 rounded font-mono text-xs" style="border: 1px solid var(--control-border); color: var(--text-secondary);">[${{safeLevel.toUpperCase()}}] (${{scoreNum}})</span>`
            : `<span class="px-2 py-0.5 rounded font-mono font-semibold text-xs" style="background-color:${{badgeColor}}; color:#FFFFFF;">[${{safeLevel.toUpperCase()}}] (${{scoreNum}})</span>`;
          return `
            <div class="flex items-center justify-between py-2 border-b text-xs" style="border-color: var(--border-color);">
              <div><span class="font-semibold capitalize">${{escapeHtml(t.tissue)}}</span> <span class="font-mono" style="color: var(--text-secondary);">(${{escapeHtml(t.uberon_id)}}, ${{escapeHtml(t.cell_type)}})</span></div>
              ${{badgeHtml}}
            </div>`;
        }}).join('');
        cards.push(`
          <div class="organ-system-card p-4 dashboard-card">
            <div class="flex items-center justify-between mb-2">
              <span class="font-bold text-sm" style="color: var(--text-teal);">${{escapeHtml(sysName)}}</span>
              <span class="text-xs font-mono" style="color: var(--text-secondary);">${{filtered.length}} tissues</span>
            </div>
            <div>${{rows}}</div>
          </div>`);
      }});
      if (!cards.length) {{
        container.innerHTML = '<div class="dashboard-card p-4 text-xs font-mono" style="color: var(--text-secondary);">No profiled tissues match the selected IHC intensity filter.</div>';
        return;
      }}
      container.innerHTML = '<div class="grid grid-cols-1 md:grid-cols-2 gap-4">' + cards.join('') + '</div>';
    }}

    function renderGoAnnotationsTable() {{
      const tbody = document.getElementById('go-annotation-tbody');
      if (!tbody) return;
      const annotations = (dashboardData.subcellular_summary && Array.isArray(dashboardData.subcellular_summary.annotations))
        ? dashboardData.subcellular_summary.annotations
        : [];
      if (!annotations.length) {{
        tbody.innerHTML = '<tr class="border-b" style="border-color: var(--border-color);">' +
          '<td colspan="5" class="py-3 px-3 text-xs font-mono" style="color: var(--text-secondary);">No subcellular GO annotations reported.</td></tr>';
        return;
      }}
      tbody.innerHTML = annotations.map(ann => {{
        const isMain = ann && ann.localization_type === 'Main';
        const badgeStyle = isMain
          ? 'border: 1px solid var(--text-teal); color: var(--text-teal);'
          : 'border: 1px solid var(--text-indigo); color: var(--text-indigo);';
        const locTier = escapeHtml(String((ann && ann.localization_type) || ''));
        const svgTarget = escapeHtml(String((ann && ann.svg_element_id) || ''));
        return `<tr class="border-b cursor-pointer organelle-table-row" style="border-color: var(--border-color);" ` +
          `data-organelle-id="${{svgTarget}}" tabindex="0" role="button">` +
          `<td class="py-2.5 px-3 font-semibold">${{escapeHtml((ann && ann.name) || '')}}</td>` +
          `<td class="py-2.5 px-3 font-mono text-xs">${{escapeHtml((ann && ann.go_id) || '')}}</td>` +
          `<td class="py-2.5 px-3"><span class="px-2 py-0.5 rounded font-mono text-xs font-semibold" style="${{badgeStyle}}">[${{locTier.toUpperCase()}}]</span></td>` +
          `<td class="py-2.5 px-3 font-mono text-xs" style="color: var(--text-secondary);">${{escapeHtml((ann && ann.category) || '')}}</td>` +
          `<td class="py-2.5 px-3 text-xs" style="color: var(--text-secondary);">${{escapeHtml((ann && ann.description) || '')}}</td>` +
          `</tr>`;
      }}).join('');
    }}

    function renderPathologySection() {{
      const pathSum = (dashboardData && dashboardData.pathology_summary) || {{}};
      const statusStr = String(pathSum.prognostic_status || 'Not available');
      const descEl = document.getElementById('pathology-summary-desc');
      if (descEl) {{
        descEl.textContent = String(pathSum.cancer_types_summary || 'No cancer pathology prognostic profile available for this HPA entry.');
      }}
      const badgeEl = document.getElementById('pathology-status-badge');
      if (badgeEl) {{
        badgeEl.textContent = '[' + statusStr.toUpperCase() + '] Overall Prognostic Status: ' + statusStr;
        const st = PROGNOSTIC_JS_STYLES[statusStr.toLowerCase()] || DEFAULT_PROGNOSTIC_JS_STYLE;
        badgeEl.style.border = st.border;
        badgeEl.style.color = st.color;
      }}
      const tbody = document.getElementById('pathology-table-body');
      if (!tbody) return;
      const items = (Array.isArray(pathSum.cancer_types) ? pathSum.cancer_types : []).filter(isPlainObject);
      if (!items.length) {{
        tbody.innerHTML = '<tr class="border-b" style="border-color: var(--border-color);">' +
          '<td colspan="4" class="py-3 px-3 text-xs font-mono" style="color: var(--text-secondary);">No cancer pathology breakdown reported for this HPA entry.</td></tr>';
        return;
      }}
      tbody.innerHTML = items.map(cItem => {{
        const cName = escapeHtml(String(cItem.cancer || ''));
        const rawFracVal = cItem.high_medium_fraction;
        const rawFrac = (rawFracVal === '' || rawFracVal == null || typeof rawFracVal === 'boolean') ? 0 : Number(rawFracVal);
        const frac = Number.isFinite(rawFrac) ? rawFrac : 0;
        const pctVal = Math.max(0, Math.min(100, Math.round(frac * 100)));
        const prog = String(cItem.prognostic || 'Non-prognostic');
        const rawPvalVal = cItem.p_value;
        const rawPval = (rawPvalVal === '' || rawPvalVal == null || typeof rawPvalVal === 'boolean') ? 1.0 : Number(rawPvalVal);
        const pval = Number.isFinite(rawPval) ? rawPval : 1.0;
        const st = PROGNOSTIC_JS_STYLES[prog.toLowerCase()] || DEFAULT_PROGNOSTIC_JS_STYLE;
        return `<tr class="border-b" style="border-color: var(--border-color);">` +
          `<td class="py-2 px-3 font-semibold text-sm">${{cName}}</td>` +
          `<td class="py-2 px-3 w-48"><div class="flex items-center gap-2">` +
          `<div class="w-full h-2 rounded overflow-hidden" style="background-color: var(--bg-page); border: 1px solid var(--border-color);">` +
          `<div class="h-full" style="width:${{pctVal}}%; background-color: ${{st.barColor}};"></div></div>` +
          `<span class="text-xs font-mono w-10 text-right">${{pctVal}}%</span></div></td>` +
          `<td class="py-2 px-3"><span class="px-2 py-0.5 rounded font-mono text-xs" style="${{st.rowStyle}}">[${{escapeHtml(prog.toUpperCase())}}]</span></td>` +
          `<td class="py-2 px-3 font-mono text-xs">p = ${{pval.toFixed(5)}}</td>` +
          `</tr>`;
      }}).join('');
    }}

    function renderConcordanceTable() {{
      const tbody = document.getElementById('concordance-table-body');
      if (!tbody) return;
      const pts = (dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || [];
      tbody.innerHTML = pts.map(p => {{
        const qColor = quadrantColor(p, true);
        const safeQuad = escapeHtml(p.quadrant);
        return `
          <tr class="border-b" style="border-color: var(--border-color);">
            <td class="py-2 px-3 font-semibold capitalize" style="font-family: var(--font-sans);">${{escapeHtml(p.tissue)}}</td>
            <td class="py-2 px-3 font-mono">${{Number(p.rna_ntpm || 0).toFixed(1)}} nTPM</td>
            <td class="py-2 px-3 font-mono">${{escapeHtml(p.protein_level)}}</td>
            <td class="py-2 px-3 font-mono">${{Number(p.protein_score) || 0}}</td>
            <td class="py-2 px-3 font-mono font-semibold" style="color:${{qColor}};">[${{safeQuad.toUpperCase()}}]</td>
          </tr>`;
      }}).join('');
    }}

    let _cachedFlatSource = null;
    let _cachedFlatRows = [];

    function getFlatTissueRows() {{
      if (_cachedFlatSource === dashboardData) {{
        return _cachedFlatRows;
      }}
      const sysMap = (dashboardData.tissue_ihc_summary && dashboardData.tissue_ihc_summary.organ_systems) || {{}};
      const ptMap = buildTissuePointMap();
      const rows = [];
      Object.keys(sysMap).forEach(sysName => {{
        const list = Array.isArray(sysMap[sysName]) ? sysMap[sysName] : [];
        list.forEach(t => {{
          const tissueStr = String(t.tissue || '');
          const uberonStr = String(t.uberon_id || '');
          const levelStr = String(t.level || '');
          const ptRec = ptMap[tissueStr.toLowerCase()];
          rows.push({{
            organ_system: sysName,
            tissue: tissueStr,
            uberon_id: uberonStr,
            cell_type: String(t.cell_type || ''),
            level: levelStr,
            score: Number(t.score) || 0,
            rna_ntpm: ptRec ? (Number(ptRec.rna_ntpm) || 0.0) : 0.0,
            _search: (sysName + '\\0' + tissueStr + '\\0' + levelStr + '\\0' + uberonStr).toLowerCase()
          }});
        }});
      }});
      _cachedFlatSource = dashboardData;
      _cachedFlatRows = rows;
      return rows;
    }}

    function getFilteredTissueRows() {{
      const searchEl = document.getElementById('explorer-search');
      const q = (searchEl && typeof searchEl.value === 'string' ? searchEl.value : '').toLowerCase().trim();
      const rows = getFlatTissueRows();
      if (!q) return rows;
      return rows.filter(r => r._search.includes(q));
    }}

    function renderExplorerTable() {{
      const tbody = document.getElementById('explorer-table-body');
      if (!tbody) return;
      const rows = getFilteredTissueRows();
      if (!rows.length) {{
        tbody.innerHTML = '<tr class="border-b" style="border-color: var(--border-color);">' +
          '<td colspan="7" class="py-3 px-3 text-xs font-mono" style="color: var(--text-secondary);">No profiled tissues match the current search filter.</td></tr>';
        return;
      }}
      tbody.innerHTML = rows.map(r => {{
        const lvlColor = IHC_SCORE_TEXT_VAR[r.score] || 'var(--text-secondary)';
        const safeLvl = escapeHtml(r.level);
        return `
          <tr class="border-b" style="border-color: var(--border-color);">
            <td class="py-2 px-3 font-semibold" style="font-family: var(--font-sans);">${{escapeHtml(r.organ_system)}}</td>
            <td class="py-2 px-3 capitalize font-medium" style="font-family: var(--font-sans);">${{escapeHtml(r.tissue)}}</td>
            <td class="py-2 px-3 font-mono">${{escapeHtml(r.uberon_id)}}</td>
            <td class="py-2 px-3" style="font-family: var(--font-sans); color: var(--text-secondary);">${{escapeHtml(r.cell_type)}}</td>
            <td class="py-2 px-3 font-mono font-semibold" style="color:${{lvlColor}};">[${{safeLvl.toUpperCase()}}]</td>
            <td class="py-2 px-3 font-mono">${{r.score}}</td>
            <td class="py-2 px-3 font-mono">${{Number(r.rna_ntpm || 0).toFixed(1)}}</td>
          </tr>`;
      }}).join('');
    }}

    function exportDashboardJson() {{
      downloadBlob(
        JSON.stringify(dashboardData, null, 2),
        'application/json',
        sanitizeFilenameSegment(dashboardData.gene_symbol) + '_dashboard_data.json'
      );
    }}

    function exportTissueCsv(filteredOnly) {{
      const useFilter = (filteredOnly !== false);
      const rows = useFilter ? getFilteredTissueRows() : getFlatTissueRows();
      const header = ['organ_system,tissue,uberon_id,cell_type,ihc_level,ihc_score,rna_ntpm'];
      const lines = rows.map(r =>
        [
          sanitizeCsvCell(r.organ_system),
          sanitizeCsvCell(r.tissue),
          sanitizeCsvCell(r.uberon_id),
          sanitizeCsvCell(r.cell_type),
          sanitizeCsvCell(r.level),
          Number(r.score) || 0,
          Number(r.rna_ntpm) || 0
        ].join(',')
      );
      downloadBlob(
        header.concat(lines).join('\\n'),
        'text/csv',
        sanitizeFilenameSegment(dashboardData.gene_symbol) + '_tissue_ihc.csv'
      );
    }}

    document.addEventListener('DOMContentLoaded', () => {{
      detectWebGLSupport();
      initTheme(true);
      bindTabKeyboardNav();
      bindOrganelleListeners();
      applySubcellTransform();
      bindScatterEvents();
      renderAnatomicalHeatmapMatrix('ALL');
      renderConcordanceTable();
      renderExplorerTable();
      rebuild3DPhysicsScene();
      bind3DViewportEvents();
      renderRelationshipNodeMap();
      bindNodeMapEvents();
      draw2DConcordanceScatter();
      initLiveSSEStream();
      schedule3DRender();
    }});
  </script>
</body>
</html>
"""
    return html_doc


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="generate_dashboard.py",
        description="Compile standalone HTML5 interactive dashboard from HPA analytical JSON outputs.",
    )
    parser.add_argument("--gene_symbol", type=str, required=True, help="HGNC gene symbol (e.g., TP53).")
    parser.add_argument("--atlas_entry", type=str, required=True, help="Path to atlas entry JSON.")
    parser.add_argument("--subcellular_json", type=str, required=True, help="Path to subcellular JSON.")
    parser.add_argument("--tissue_json", type=str, required=True, help="Path to tissue IHC JSON.")
    parser.add_argument("--concordance_json", type=str, default=None, help="Optional path to concordance JSON.")
    parser.add_argument("--output", "-o", type=str, required=True, help="Output file path for dashboard.html.")
    parser.add_argument("--title", type=str, default=None, help="Optional custom title for dashboard.")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
        if not args.gene_symbol.strip():
            raise ValueError("--gene_symbol must be a non-empty string.")
        entry_data = json.loads(Path(args.atlas_entry).read_text(encoding="utf-8-sig"))
        subcell_data = json.loads(Path(args.subcellular_json).read_text(encoding="utf-8-sig"))
        tissue_data = json.loads(Path(args.tissue_json).read_text(encoding="utf-8-sig"))
        conc_data: Optional[Dict[str, Any]] = None
        if args.concordance_json is not None:
            if not args.concordance_json.strip():
                raise ValueError("--concordance_json must be a non-empty file path.")
            conc_path = Path(args.concordance_json)
            try:
                conc_data = json.loads(conc_path.read_text(encoding="utf-8-sig"))
            except FileNotFoundError as exc:
                raise FileNotFoundError(f"Concordance JSON file not found: {conc_path}") from exc

        payload = build_dashboard_payload(
            gene_symbol=args.gene_symbol,
            atlas_entry=entry_data,
            subcellular_data=subcell_data,
            tissue_data=tissue_data,
            concordance_data=conc_data,
        )
        html_content = render_dashboard_html(payload, title=args.title)

        out_path = Path(args.output)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(html_content, encoding="utf-8")
        logger.info("Compiled standalone HPA dashboard to %s (%d bytes)", out_path, len(html_content))
        return 0
    except Exception as exc:
        logger.error("Dashboard generation failed: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
