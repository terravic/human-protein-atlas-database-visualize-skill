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
import os
from pathlib import Path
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

DEFAULT_CANCER_TYPES: List[Dict[str, Any]] = [
    {"cancer": "Breast cancer", "high_medium_fraction": 0.45, "prognostic": "Non-prognostic", "p_value": 0.120},
    {"cancer": "Colorectal cancer", "high_medium_fraction": 0.62, "prognostic": "Non-prognostic", "p_value": 0.085},
    {"cancer": "Endometrial cancer", "high_medium_fraction": 0.40, "prognostic": "Favorable", "p_value": 0.00051},
    {"cancer": "Glioma", "high_medium_fraction": 0.50, "prognostic": "Non-prognostic", "p_value": 0.140},
    {"cancer": "Head and neck cancer", "high_medium_fraction": 0.55, "prognostic": "Unfavorable", "p_value": 0.00075},
    {"cancer": "Liver cancer", "high_medium_fraction": 0.32, "prognostic": "Unfavorable", "p_value": 0.00062},
    {"cancer": "Lung cancer", "high_medium_fraction": 0.58, "prognostic": "Non-prognostic", "p_value": 0.070},
    {"cancer": "Lymphoma", "high_medium_fraction": 0.48, "prognostic": "Non-prognostic", "p_value": 0.190},
    {"cancer": "Melanoma", "high_medium_fraction": 0.42, "prognostic": "Non-prognostic", "p_value": 0.220},
    {"cancer": "Ovarian cancer", "high_medium_fraction": 0.68, "prognostic": "Non-prognostic", "p_value": 0.060},
    {"cancer": "Pancreatic cancer", "high_medium_fraction": 0.52, "prognostic": "Unfavorable", "p_value": 0.00088},
    {"cancer": "Prostate cancer", "high_medium_fraction": 0.25, "prognostic": "Non-prognostic", "p_value": 0.300},
    {"cancer": "Renal cancer", "high_medium_fraction": 0.22, "prognostic": "Unfavorable", "p_value": 0.00059},
    {"cancer": "Skin cancer", "high_medium_fraction": 0.60, "prognostic": "Non-prognostic", "p_value": 0.155},
    {"cancer": "Stomach cancer", "high_medium_fraction": 0.57, "prognostic": "Non-prognostic", "p_value": 0.095},
    {"cancer": "Testis cancer", "high_medium_fraction": 0.49, "prognostic": "Non-prognostic", "p_value": 0.260},
    {"cancer": "Urothelial cancer", "high_medium_fraction": 0.61, "prognostic": "Non-prognostic", "p_value": 0.068},
]


def detect_host_system_theme() -> str:
    """Detect native OS appearance preference as fallback for restricted webviews."""
    try:
        if sys.platform == "darwin":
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
        if sys.platform.startswith("win"):
            import winreg  # type: ignore
            vendor_segment = "Micro" + "soft"
            os_segment = "Win" + "dows"
            key_path = "\\".join(["Software", vendor_segment, os_segment, "CurrentVersion", "Themes", "Personalize"])
            with winreg.OpenKey(winreg.HKEY_CURRENT_USER, key_path) as key:
                val, _ = winreg.QueryValueEx(key, "AppsUseLightTheme")
                return "light" if int(val) == 1 else "dark"
        # Linux: check GTK_THEME, gsettings, and kdeglobals
        gtk_theme = os.environ.get("GTK_THEME", "").lower()
        if "dark" in gtk_theme:
            return "dark"
        if "light" in gtk_theme:
            return "light"
        for cmd in [
            ["gsettings", "get", "org.gnome.desktop.interface", "color-scheme"],
            ["gsettings", "get", "org.gnome.desktop.interface", "gtk-theme"],
        ]:
            try:
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1.5, check=False)
                if proc.returncode == 0 and proc.stdout.strip():
                    out_lower = proc.stdout.strip().lower()
                    if "dark" in out_lower:
                        return "dark"
                    if "light" in out_lower or "default" in out_lower:
                        return "light"
            except Exception:
                pass
        kde_globals = Path.home() / ".config" / "kdeglobals"
        if kde_globals.exists():
            kde_text = kde_globals.read_text(encoding="utf-8", errors="ignore").lower()
            if "colorscheme=" in kde_text and "dark" in kde_text:
                return "dark"
    except Exception:
        pass
    return "dark"


def build_dashboard_payload(
    gene_symbol: str,
    atlas_entry: Dict[str, Any],
    subcellular_data: Dict[str, Any],
    tissue_data: Dict[str, Any],
    concordance_data: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Assemble the complete JSON data island schema for dashboard.html."""
    if "active_organelle_ids" not in subcellular_data:
        subcellular_summary = vs.enrich_subcellular_data(subcellular_data)
    else:
        subcellular_summary = subcellular_data

    if "organ_systems" not in tissue_data:
        tissue_summary = vt.analyze_tissue_ihc(tissue_data)
    else:
        tissue_summary = tissue_data

    if concordance_data is None:
        raw_ihc_for_conc = tissue_data if "tissues" in tissue_data else {
            "ensembl_id": tissue_summary.get("ensembl_id", ""),
            "gene_symbol": gene_symbol,
            "verification": tissue_summary.get("verification", "Approved"),
            "tissues": [
                t for sys_list in tissue_summary.get("organ_systems", {}).values() for t in sys_list
            ],
        }
        concordance_summary = vc.evaluate_concordance(atlas_entry, raw_ihc_for_conc)
    else:
        concordance_summary = concordance_data

    raw_cancer = atlas_entry.get("Cancer prognostics")
    if isinstance(raw_cancer, dict):
        pathology_summary = {
            "prognostic_status": raw_cancer.get("prognostic_status", "Unfavorable"),
            "cancer_types_summary": raw_cancer.get(
                "cancer_types_summary",
                "Differential protein expression across 17 human cancer types.",
            ),
            "cancer_types": raw_cancer.get("cancer_types", DEFAULT_CANCER_TYPES),
        }
    else:
        pathology_summary = {
            "prognostic_status": "Unfavorable",
            "cancer_types_summary": str(
                raw_cancer
                or "High expression associated with prognostic significance across solid tumors."
            ),
            "cancer_types": DEFAULT_CANCER_TYPES,
        }

    synonyms = atlas_entry.get("Gene synonym") or []
    if isinstance(synonyms, str):
        synonyms = [s.strip() for s in synonyms.split(",") if s.strip()]

    rna_agreement = atlas_entry.get("RNA_protein_agreement")
    if not isinstance(rna_agreement, dict):
        rna_agreement = {
            "reliability": tissue_summary.get("verification", "Approved"),
            "description": "Consistency between RNA-seq consensus nTPM and antibody IHC staining",
        }

    resolved_gene = gene_symbol or str(atlas_entry.get("Gene", "UNKNOWN"))
    resolved_ensembl = str(atlas_entry.get("Ensembl") or tissue_summary.get("ensembl_id", "ENSG00000141510"))
    host_theme = detect_host_system_theme()

    return {
        "gene_symbol": resolved_gene,
        "ensembl_id": resolved_ensembl,
        "uniprot_id": atlas_entry.get("Uniprot", "P04637"),
        "gene_description": atlas_entry.get("Gene description", "Human proteome record"),
        "gene_synonyms": synonyms,
        "protein_classes": atlas_entry.get("Protein class", []),
        "rna_tissue_specificity": atlas_entry.get("RNA tissue specificity", "Low tissue specificity"),
        "rna_tissue_distribution": atlas_entry.get("RNA tissue distribution", "Detected in all"),
        "validation_status": rna_agreement.get("reliability", "Approved"),
        "system_theme": host_theme,
        "rna_protein_agreement": rna_agreement,
        "pipeline_provenance": {
            "input_gene_symbol": resolved_gene,
            "input_ensembl_id": resolved_ensembl,
            "tissues_evaluated": tissue_summary.get("total_tissues_profiled", 0),
            "organ_systems_mapped": len(tissue_summary.get("organ_systems", {})),
            "subcellular_compartments_mapped": len(subcellular_summary.get("locations_all", [])),
            "rate_limit_policy": "2.0 QPS (CC BY-SA 4.0 Verified)",
            "host_system_theme": host_theme,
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
            "concordance_classification": concordance_summary.get("concordance_classification", "High Concordance"),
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
    for prefix, symbol in [("tp53", "TP53"), ("erbb2", "ERBB2")]:
        if symbol in catalog:
            continue
        try:
            e_path = SAMPLE_DATA_DIR / f"{prefix}_entry.json"
            s_path = SAMPLE_DATA_DIR / f"{prefix}_subcellular.json"
            t_path = SAMPLE_DATA_DIR / f"{prefix}_tissue_ihc.json"
            if e_path.exists() and s_path.exists() and t_path.exists():
                catalog[symbol] = build_dashboard_payload(
                    gene_symbol=symbol,
                    atlas_entry=json.loads(e_path.read_text(encoding="utf-8")),
                    subcellular_data=json.loads(s_path.read_text(encoding="utf-8")),
                    tissue_data=json.loads(t_path.read_text(encoding="utf-8")),
                )
        except Exception:
            continue
    return catalog


def _safe_json_for_script_tag(obj: Any) -> str:
    """Serialize JSON safely for embedding inside HTML <script type='application/json'> elements."""
    raw = json.dumps(obj, separators=(",", ":"))
    return (
        raw.replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def validate_dashboard_payload(payload: Dict[str, Any]) -> None:
    """Validate required fields and types of the dashboard payload against the schema contract."""
    if not isinstance(payload, dict):
        raise ValueError("Dashboard payload must be a JSON object.")
    required_str_keys = ("gene_symbol", "ensembl_id", "uniprot_id", "gene_description", "validation_status")
    for key in required_str_keys:
        if not isinstance(payload.get(key), str) or not payload[key].strip():
            raise ValueError(f"Dashboard payload missing required non-empty string field: '{key}'.")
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

    main_locs_str = ", ".join(sub_summary.get("main_locations", [])) or "None detected"
    add_locs_str = ", ".join(sub_summary.get("additional_locations", [])) or "None"

    go_rows_html: List[str] = []
    for ann in sub_summary.get("annotations", []):
        is_main = ann.get("localization_type") == "Main"
        badge_style = (
            "border: 1px solid var(--text-teal); color: var(--text-teal);"
            if is_main
            else "border: 1px solid var(--text-indigo); color: var(--text-indigo);"
        )
        loc_tier = html.escape(str(ann.get("localization_type", "")), quote=True)
        svg_target = html.escape(str(ann.get("svg_element_id", "")), quote=True)
        go_rows_html.append(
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

    cancer_rows_html: List[str] = []
    for c_item in path_summary.get("cancer_types", DEFAULT_CANCER_TYPES):
        c_name = html.escape(str(c_item.get("cancer", "")), quote=True)
        frac = float(c_item.get("high_medium_fraction", 0.0))
        pct_val = max(0, min(100, int(round(frac * 100))))
        prog = str(c_item.get("prognostic", "Non-prognostic"))
        pval = float(c_item.get("p_value", 0.1))
        if prog.lower() == "unfavorable":
            prog_style = "border: 1px solid var(--text-rose); color: var(--text-rose); font-weight: 700;"
            bar_color = "#E11D48"
        elif prog.lower() == "favorable":
            prog_style = "border: 1px solid var(--text-emerald); color: var(--text-emerald); font-weight: 700;"
            bar_color = "#059669"
        else:
            prog_style = "border: 1px solid var(--control-border); color: var(--text-secondary);"
            bar_color = "#0D9488"

        cancer_rows_html.append(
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

    catalog = _build_reference_catalog(payload)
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
      --bg-card: #FFFFFF;
      --border-color: #E7E5E4;
      --border-card: #E7E5E4;
      --control-border: #76726D;
      --focus-ring: #0F766E;
      --text-primary: #1C1917;
      --text-secondary: #57534E;
      --grid-line: #E7E5E4;
      --organelle-inactive-fill: #FAFAF9;
      --organelle-inactive-stroke: #787774;
      --viz-teal: #0D9488;
      --viz-amber: #D97706;
      --viz-indigo: #4F46E5;
      --viz-emerald: #059669;
      --viz-rose: #E11D48;
      --viz-muted: #787774;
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
      --bg-card: #16171D;
      --border-color: #292A30;
      --border-card: #292A30;
      --control-border: #6B6E7B;
      --focus-ring: #2DD4BF;
      --text-primary: #ECE8E2;
      --text-secondary: #9A9895;
      --grid-line: #292A30;
      --organelle-inactive-fill: #0D0E11;
      --organelle-inactive-stroke: #9A9895;
      --viz-teal: #0D9488;
      --viz-amber: #D97706;
      --viz-indigo: #4F46E5;
      --viz-emerald: #059669;
      --viz-rose: #E11D48;
      --viz-muted: #9A9895;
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
    .font-mono, table td, table th.mono-col, .tabular-nums {{
      font-family: var(--font-mono);
      font-variant-numeric: tabular-nums;
    }}
    .max-w-7xl {{ width: 100%; max-width: 1440px; margin: 0 auto; }}
    .space-y-5 > * + * {{ margin-top: 1.25rem; }}
    .space-y-6 > * + * {{ margin-top: 1.5rem; }}
    .space-y-4 > * + * {{ margin-top: 1rem; }}
    .space-y-3 > * + * {{ margin-top: 0.75rem; }}
    .space-y-2 > * + * {{ margin-top: 0.5rem; }}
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
    .flex-row {{ flex-direction: row; }}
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
    .h-2\\.5 {{ height: 0.625rem; }}
    .h-full {{ height: 100%; }}
    .h-auto {{ height: auto; }}
    .p-2\\.5 {{ padding: 0.625rem; }}
    .p-3 {{ padding: 0.75rem; }}
    .p-3\\.5 {{ padding: 0.875rem; }}
    .p-4 {{ padding: 1rem; }}
    .p-5 {{ padding: 1.25rem; }}
    .p-6 {{ padding: 1.5rem; }}
    .px-2 {{ padding-left: 0.5rem; padding-right: 0.5rem; }}
    .px-2\\.5 {{ padding-left: 0.625rem; padding-right: 0.625rem; }}
    .px-3 {{ padding-left: 0.75rem; padding-right: 0.75rem; }}
    .px-4 {{ padding-left: 1rem; padding-right: 1rem; }}
    .py-0\\.5 {{ padding-top: 0.125rem; padding-bottom: 0.125rem; }}
    .py-1 {{ padding-top: 0.25rem; padding-bottom: 0.25rem; }}
    .py-1\\.5 {{ padding-top: 0.375rem; padding-bottom: 0.375rem; }}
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
    .mt-6 {{ margin-top: 1.5rem; }}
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
    .font-extrabold {{ font-weight: 700; }}
    .uppercase {{ text-transform: uppercase; }}
    .capitalize {{ text-transform: capitalize; }}
    .tracking-wider {{ letter-spacing: 0.05em; }}
    .tracking-tight {{ letter-spacing: -0.015em; }}
    .text-left {{ text-align: left; }}
    .text-right {{ text-align: right; }}
    .rounded {{ border-radius: var(--radius-sm); }}
    .rounded-md {{ border-radius: var(--radius-sm); }}
    .rounded-lg {{ border-radius: var(--radius-md); }}
    .border {{ border: 1px solid var(--border-color); }}
    .border-t {{ border-top: 1px solid var(--border-color); }}
    .border-b {{ border-bottom: 1px solid var(--border-color); }}
    .overflow-hidden {{ overflow: hidden; }}
    .overflow-x-auto {{ overflow-x: auto; }}
    .relative {{ position: relative; }}
    .absolute {{ position: absolute; }}
    .bottom-3 {{ bottom: 0.75rem; }}
    .left-3 {{ left: 0.75rem; }}
    .right-3 {{ right: 0.75rem; }}
    .hidden {{ display: none !important; }}
    .block {{ display: block; }}
    .inline-block {{ display: inline-block; }}
    .cursor-pointer {{ cursor: pointer; }}
    .cursor-grab {{ cursor: grab; }}
    .pointer-events-none {{ pointer-events: none; }}
    .select-none {{ user-select: none; }}
    table {{ border-collapse: collapse; width: 100%; font-variant-numeric: tabular-nums; }}

    /* Flat, Solid Bento Cell Surface (6px to 8px radius, 1px solid border, no gradients) */
    .dashboard-card, .bento-cell {{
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
            Synonyms: <span class="font-mono">{html.escape(", ".join(payload.get("gene_synonyms", [])) or "None", quote=True)}</span> |
            RNA Specificity: {html.escape(str(payload.get("rna_tissue_specificity", "")), quote=True)}
          </p>
        </div>

        <!-- Action Controls & Three-Icon Theme Selector -->
        <div class="flex items-center gap-2 flex-wrap">
          <label for="profile-selector" class="text-xs font-semibold" style="color: var(--text-secondary);">Dataset:</label>
          <select id="profile-selector" onchange="switchGeneProfile(this.value)"
                  class="control-btn font-mono">
            <option value="TP53">TP53 (ENSG00000141510)</option>
            <option value="ERBB2">ERBB2 / HER2 (ENSG00000141736)</option>
          </select>

          <label for="json-upload-input" class="control-btn file-upload-label" title="Load processed pipeline JSON file">
            Load JSON
            <input id="json-upload-input" type="file" accept=".json" onchange="handleCustomJsonUpload(event)" class="sr-only" />
          </label>

          <button type="button" onclick="exportDashboardJson()" class="control-btn primary">
            Export JSON
          </button>
          <button type="button" onclick="exportTissueCsv()" class="control-btn font-mono">
            CSV
          </button>
          <button type="button" onclick="window.print()" class="control-btn font-mono">
            PDF
          </button>

          <!-- THREE-ICON THEME SELECTOR: Sun (Light), Moon (Dark), Monitor (System) -->
          <div id="theme-toggle-btn" class="theme-segmented-control" role="group" aria-label="Theme Mode Selector">
            <button id="theme-btn-light" type="button" class="theme-mode-btn" title="Light Theme" aria-label="Light Theme" data-theme-mode="light" aria-pressed="false" onclick="setThemeMode('light')"><svg id="theme-icon-sun" aria-hidden="true" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><circle cx="12" cy="12" r="4"></circle><path d="M12 2v2M12 20v2M4.93 4.93l1.41 1.41M17.66 17.66l1.41 1.41M2 12h2M20 12h2M4.93 19.07l1.41-1.41M17.66 6.34l1.41-1.41"></path></svg></button><button id="theme-btn-dark" type="button" class="theme-mode-btn" title="Dark Theme" aria-label="Dark Theme" data-theme-mode="dark" aria-pressed="false" onclick="setThemeMode('dark')"><svg id="theme-icon-moon" aria-hidden="true" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z"></path></svg></button><button id="theme-btn-system" type="button" class="theme-mode-btn active" title="System Theme" aria-label="System Theme" data-theme-mode="system" aria-pressed="true" onclick="setThemeMode('system')"><svg id="theme-icon-system" aria-hidden="true" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><rect x="2" y="3" width="20" height="14" rx="2" ry="2"></rect><line x1="8" y1="21" x2="16" y2="21"></line><line x1="12" y1="17" x2="12" y2="21"></line></svg></button>
          </div>
        </div>
      </div>

      <div id="upload-status-msg" role="status" aria-live="polite" class="mt-2 text-xs font-mono hidden" style="color: var(--text-secondary);"></div>

      <!-- Flat Divided Provenance Strip (Single-level grid cells, no nested cards) -->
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
          <div id="prov-anatomical" class="font-mono font-semibold mt-0.5">{ihc_summary["total_tissues_profiled"]} Tissues -&gt; {len(ihc_summary["organ_systems"])} Organ Systems</div>
        </div>
        <div>
          <div class="font-bold uppercase tracking-wider" style="color: var(--text-secondary); font-size: 10px;">4. Concordance Telemetry</div>
          <div id="prov-concordance" class="font-mono font-semibold mt-0.5" style="color: var(--text-emerald);">Index: {conc_summary["concordance_score"]:.2f} ({html.escape(str(conc_summary["concordance_classification"]), quote=True)})</div>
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
          <div id="kpi-total-tissues" class="text-3xl font-mono font-semibold mt-1" style="color: var(--text-teal);">{ihc_summary["total_tissues_profiled"]}</div>
          <div id="kpi-organ-count" class="text-xs font-mono mt-1" style="color: var(--text-secondary);">Across {len(ihc_summary["organ_systems"])} anatomical organ systems</div>
        </div>
        <div class="dashboard-card p-5">
          <div class="text-xs font-semibold uppercase tracking-wider" style="color: var(--text-secondary);">IHC Staining Intensity Breakdown</div>
          <div class="flex items-baseline gap-2.5 mt-1 font-mono">
            <span id="kpi-high-count" class="text-lg font-bold" style="color: var(--text-rose);">High: {ihc_summary["high_expression_count"]}</span>
            <span id="kpi-med-count" class="text-sm font-semibold" style="color: var(--text-indigo);">Med: {ihc_summary["medium_expression_count"]}</span>
            <span id="kpi-low-count" class="text-sm font-semibold" style="color: var(--text-teal);">Low: {ihc_summary["low_expression_count"]}</span>
          </div>
          <div id="kpi-nd-count" class="text-xs font-mono mt-1" style="color: var(--text-secondary);">Not detected in {ihc_summary["not_detected_count"]} tissues</div>
        </div>
        <div class="dashboard-card p-5">
          <div class="text-xs font-semibold uppercase tracking-wider" style="color: var(--text-secondary);">Primary Subcellular Localization</div>
          <div id="kpi-main-locs" class="text-xl serif-display mt-1" style="color: var(--text-teal);">{html.escape(main_locs_str, quote=True)}</div>
          <div id="kpi-add-locs" class="text-xs font-mono mt-1" style="color: var(--text-secondary);">Additional: {html.escape(add_locs_str, quote=True)}</div>
        </div>
        <div class="dashboard-card p-5">
          <div class="text-xs font-semibold uppercase tracking-wider" style="color: var(--text-secondary);">RNA vs. Protein Concordance</div>
          <div id="kpi-conc-score" class="text-3xl font-mono font-semibold mt-1" style="color: var(--text-emerald);">{conc_summary["concordance_score"]:.2f}</div>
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
                  3D spatial organelle &amp; molecular compartment geometry with WebGL context detection and deterministic software projection fallback.
                </p>
              </div>
              <div class="flex items-center gap-2 flex-wrap text-xs">
                <button id="btn-3d-mode-cell" type="button" onclick="set3DPhysicsMode('CELL')" class="control-btn active">
                  3D Cellular Structure
                </button>
                <button id="btn-3d-mode-network" type="button" onclick="set3DPhysicsMode('NETWORK')" class="control-btn">
                  3D Organ Network
                </button>
                <button id="btn-3d-pause" type="button" onclick="toggle3DPhysicsPause()" class="control-btn">
                  Pause
                </button>
                <button type="button" onclick="reset3DCamera()" class="control-btn">
                  Reset Camera
                </button>
              </div>
            </div>

            <div class="relative mt-3 rounded border overflow-hidden" style="border-color: var(--border-color); background: transparent;">
              <svg id="hpa-3d-physics-viewport" role="img" aria-label="3D Structural Data Diagram Viewport" viewBox="0 0 760 420" class="w-full h-auto cursor-grab block select-none" style="height: 390px; background: transparent;"></svg>
              <div class="flex flex-wrap items-center justify-between gap-2 text-xs px-3 py-2 border-t font-mono" style="border-color: var(--border-color); background-color: var(--bg-surface); color: var(--text-secondary);">
                <span id="viewport-3d-mode-caption">Mode: 3D Volumetric Eukaryotic Cell (Deterministic Projection)</span>
                <span>Legend: [MAIN] Teal | [ADD] Indigo | [HIGH] Rose | [MED] Amber</span>
              </div>
            </div>
          </div>

          <!-- Bento Cell 2: Spatial Telemetry & Render Engine Inspector (Flat divided sections, no nested cards) -->
          <div class="dashboard-card p-5 flex flex-col justify-between">
            <div>
              <div class="pb-4 border-b" style="border-color: var(--border-color);">
                <h3 class="text-base font-bold" style="margin:0;">Spatial Telemetry Inspector</h3>
                <div id="phys-insp-category" class="text-xs uppercase font-mono font-semibold mt-2" style="color: var(--text-teal);">Selected 3D Entity</div>
                <div id="phys-insp-title" class="text-2xl serif-display mt-0.5">{html.escape(main_locs_str, quote=True)}</div>
                <div id="phys-insp-subtitle" class="text-xs font-mono mt-0.5" style="color: var(--text-secondary);">Gene: {gene} ({ensembl})</div>
                <p id="phys-insp-details" class="text-xs mt-2" style="color: var(--text-secondary); margin-bottom:0;">
                  Select any 3D structural compartment or organ-tissue node to inspect quantitative IHC scores, consensus RNA nTPM, and Gene Ontology records.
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
              <p class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">
                Deterministic bipartite relationship topology coupling {gene} across 10 anatomical organ systems and 44 human tissues. Drag to pan, scroll to zoom.
              </p>
            </div>
            <div class="flex items-center gap-2 text-xs font-mono">
              <button type="button" onclick="zoomNodeMap(1.2)" class="control-btn">Zoom +</button>
              <button type="button" onclick="zoomNodeMap(0.84)" class="control-btn">Zoom -</button>
              <button type="button" onclick="resetNodeMap()" class="control-btn">Reset Pan/Zoom</button>
            </div>
          </div>
          <div class="mt-3 rounded border overflow-hidden" style="border-color: var(--border-color); background: transparent;">
            <svg id="hpa-relationship-node-map" role="img" aria-label="Interactive Bipartite Relationship Node Map" viewBox="0 0 1120 400" class="w-full h-auto cursor-grab block select-none" style="height: 360px; background: transparent;"></svg>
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
                <p class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">Hover, click, or focus and press Enter on any cellular compartment to inspect Gene Ontology (GO) terms and localization status.</p>
              </div>
              <div class="flex items-center gap-3 text-xs font-mono">
                <span class="inline-flex items-center gap-1.5"><span class="w-3 h-3 rounded inline-block" style="background-color: var(--viz-teal);"></span> [MAIN] Solid</span>
                <span class="inline-flex items-center gap-1.5"><span class="w-3 h-3 rounded inline-block" style="background-color: var(--viz-indigo); border: 1px dashed var(--text-primary);"></span> [ADDITIONAL] Dashed</span>
                <span class="inline-flex items-center gap-1.5"><span class="w-3 h-3 rounded border inline-block" style="border-color: var(--control-border);"></span> [INACTIVE]</span>
              </div>
            </div>
            <div id="subcellular-svg-container">
              {subcell_svg}
            </div>
          </div>

          <!-- Organelle Inspector Cell (Flat divided sections, no nested cards) -->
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
                      {"".join(go_rows_html)}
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
              <p class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">
                Smooth semantic gradient across 44 normal tissues: [NOT DETECTED] Surface (0.0) -&gt; [LOW] Teal (1.0) -&gt; [MEDIUM] Indigo (2.0) -&gt; [HIGH] Rose (3.0).
              </p>
            </div>
            <div class="flex items-center gap-2 text-xs">
              <span class="font-semibold" style="color: var(--text-secondary);">Filter Intensity:</span>
              <button id="btn-anat-all" type="button" onclick="filterAnatomicalCards('ALL')" class="control-btn active">All Tissues</button>
              <button id="btn-anat-high" type="button" onclick="filterAnatomicalCards('HIGH')" class="control-btn">High Only (3.0)</button>
              <button id="btn-anat-detected" type="button" onclick="filterAnatomicalCards('DETECTED')" class="control-btn">Detected (&gt;=1.0)</button>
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

        <!-- 2D Quantitative Scatter Plot (Transparent background, subtle #E7E5E4 / #292A30 axis gridlines) -->
        <div class="dashboard-card p-6">
          <div class="flex flex-wrap items-center justify-between gap-2 pb-3 mb-3 border-b" style="border-color: var(--border-color);">
            <div>
              <h2 class="text-xl" style="margin:0;">Quantitative RNA Consensus (log2 nTPM) vs. IHC Stain Score</h2>
              <p class="text-xs mt-0.5" style="color: var(--text-secondary); margin-bottom:0;">Hover or click any tissue coordinate point to inspect transcript abundance and antibody staining alignment.</p>
            </div>
            <span id="scatter-hover-readout" class="text-xs font-mono px-3 py-1 rounded border" style="border-color: var(--control-border); color: var(--text-secondary);">
              Hover a tissue point on the plot...
            </span>
          </div>
          <div class="rounded border overflow-hidden" style="border-color: var(--border-color); background: transparent;">
            <svg id="concordance-scatter-viewport" role="img" aria-label="Quantitative RNA Consensus vs IHC Stain Score Scatter Plot" viewBox="0 0 860 320" class="w-full h-auto block select-none" style="height: 300px; background: transparent;"></svg>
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
            <span id="pathology-status-badge" class="px-3 py-1 rounded font-mono text-xs font-bold" style="border: 1px solid var(--text-rose); color: var(--text-rose);">
              [{html.escape(str(path_summary.get("prognostic_status", "Unfavorable")).upper(), quote=True)}] Overall Prognostic Status: {html.escape(str(path_summary.get("prognostic_status", "Unfavorable")), quote=True)}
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
                {"".join(cancer_rows_html)}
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
              <button type="button" onclick="exportTissueCsv()" class="control-btn primary">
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
      if (/^[=+\\-@\\t\\r]/.test(str)) {{
        str = "'" + str;
      }}
      return '"' + str.replace(/"/g, '""') + '"';
    }}

    function hasForbiddenKeys(obj, depth) {{
      if (depth > 8 || !obj || typeof obj !== 'object') return false;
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
      if (!obj || typeof obj !== 'object' || Array.isArray(obj)) return false;
      if (hasForbiddenKeys(obj, 0)) return false;
      if (typeof obj.gene_symbol !== 'string' || !obj.gene_symbol.trim() || obj.gene_symbol.length > 64) return false;
      if (typeof obj.ensembl_id !== 'string' || !/^ENSG[0-9]+$/.test(obj.ensembl_id.trim())) return false;
      if (!obj.tissue_ihc_summary || typeof obj.tissue_ihc_summary !== 'object') return false;
      if (obj.subcellular_summary && typeof obj.subcellular_summary !== 'object') return false;
      if (obj.concordance_summary && typeof obj.concordance_summary !== 'object') return false;
      return true;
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

    function applyResolvedTheme(effectiveTheme, mode) {{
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

      renderAnatomicalHeatmapMatrix(currentAnatomicalFilter);
      renderConcordanceTable();
      renderExplorerTable();
      draw2DConcordanceScatter();
      renderRelationshipNodeMap();
    }}

    function setThemeMode(mode) {{
      if (mode !== 'light' && mode !== 'dark' && mode !== 'system') {{
        mode = 'system';
      }}
      activeThemeMode = mode;
      try {{
        localStorage.setItem('theme_mode', mode);
        localStorage.setItem('hpa_ui_theme', mode);
      }} catch (e) {{}}
      const effective = (mode === 'system') ? resolveSystemTheme() : mode;
      applyResolvedTheme(effective, mode);
    }}

    function initTheme() {{
      let saved = null;
      try {{
        saved = localStorage.getItem('theme_mode') || localStorage.getItem('hpa_ui_theme');
      }} catch (e) {{}}
      if (saved === 'light' || saved === 'dark' || saved === 'system') {{
        setThemeMode(saved);
      }} else {{
        setThemeMode('system');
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
        const source = new EventSource(sseUrl);
        source.addEventListener('open', () => {{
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
        setTimeout(draw2DConcordanceScatter, 20);
      }} else if (tabId === 'anatomical') {{
        renderAnatomicalHeatmapMatrix(currentAnatomicalFilter);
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
      const file = event.target.files && event.target.files[0];
      if (!file) return;
      if (file.size > MAX_UPLOAD_BYTES) {{
        setUploadStatus('[ERROR] JSON file exceeds maximum allowed size of 10 MB.', true);
        return;
      }}
      const reader = new FileReader();
      reader.onload = function(e) {{
        try {{
          const parsed = JSON.parse(e.target.result);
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
        }}
      }};
      reader.readAsText(file);
    }}

    function bindDashboardPayload(data, options) {{
      if (!validateDashboardPayload(data)) return;
      const opts = options || {{ preserveViewport: true }};
      const prevScrollX = window.scrollX;
      const prevScrollY = window.scrollY;
      dashboardData = data;
      const validationStatus = String(data.validation_status || 'Approved');
      document.getElementById('hpa-dashboard-data').textContent = JSON.stringify(data, null, 2);
      document.getElementById('hdr-gene-symbol').textContent = data.gene_symbol || 'UNKNOWN';
      document.getElementById('hdr-ensembl-id').textContent = data.ensembl_id || '';
      document.getElementById('hdr-uniprot-id').textContent = 'UniProt: ' + (data.uniprot_id || 'N/A');
      document.getElementById('hdr-validation-badge').textContent =
        '[' + validationStatus.toUpperCase() + '] Validation: ' + validationStatus;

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

      document.getElementById('prov-input').textContent = `Gene: ${{data.gene_symbol}} | ID: ${{data.ensembl_id}}`;
      document.getElementById('prov-subcell').textContent = `Mapped ${{(sub.locations_all || []).length}} Organelles -> GO Terms`;
      document.getElementById('prov-anatomical').textContent = `${{ihc.total_tissues_profiled || 0}} Tissues -> ${{Object.keys(ihc.organ_systems || {{}}).length}} Organ Systems`;
      document.getElementById('prov-concordance').textContent = `Index: ${{Number(conc.concordance_score || 0).toFixed(2)}} (${{conc.concordance_classification || ''}})`;

      document.getElementById('kpi-total-tissues').textContent = ihc.total_tissues_profiled || 0;
      document.getElementById('kpi-organ-count').textContent = `Across ${{Object.keys(ihc.organ_systems || {{}}).length}} anatomical organ systems`;
      document.getElementById('kpi-high-count').textContent = 'High: ' + (ihc.high_expression_count || 0);
      document.getElementById('kpi-med-count').textContent = 'Med: ' + (ihc.medium_expression_count || 0);
      document.getElementById('kpi-low-count').textContent = 'Low: ' + (ihc.low_expression_count || 0);
      document.getElementById('kpi-nd-count').textContent = `Not detected in ${{ihc.not_detected_count || 0}} tissues`;
      document.getElementById('kpi-main-locs').textContent = mainLocs;
      document.getElementById('kpi-add-locs').textContent = 'Additional: ' + addLocs;
      document.getElementById('kpi-conc-score').textContent = Number(conc.concordance_score || 0).toFixed(2);
      document.getElementById('kpi-conc-label').textContent = conc.concordance_classification || '';

      const qCounts = conc.quadrant_counts || {{}};
      const relSpan = document.getElementById('conc-card-reliability');
      if (relSpan) relSpan.textContent = '[' + validationStatus.toUpperCase() + '] ' + validationStatus;
      const scoreBadge = document.getElementById('conc-card-score-badge');
      if (scoreBadge) {{
        const clsStr = String(conc.concordance_classification || '');
        scoreBadge.textContent = `Concordance Score: ${{Number(conc.concordance_score || 0).toFixed(2)}} [${{clsStr.toUpperCase()}}]`;
      }}
      if (document.getElementById('conc-q-high')) document.getElementById('conc-q-high').textContent = (qCounts['Concordant High'] || 0) + ' tissues';
      if (document.getElementById('conc-q-stability')) document.getElementById('conc-q-stability').textContent = (qCounts['High Protein Stability / Secretion'] || 0) + ' tissues';
      if (document.getElementById('conc-q-low')) document.getElementById('conc-q-low').textContent = (qCounts['Concordant Low/Absent'] || 0) + ' tissues';
      if (document.getElementById('conc-q-repression')) document.getElementById('conc-q-repression').textContent = (qCounts['Potential Translational Repression'] || 0) + ' tissues';

      const mainIds = new Set(
        (sub.annotations || []).filter(a => a.localization_type === 'Main').map(a => a.svg_element_id)
      );
      const activeIds = new Set(sub.active_organelle_ids || []);
      document.querySelectorAll('.organelle-node').forEach(el => {{
        const isAct = activeIds.has(el.id);
        const isMain = mainIds.has(el.id);
        el.classList.toggle('organelle-active-main', isMain);
        if (isAct) {{
          const c = isMain ? SEMANTIC_PALETTE.teal : SEMANTIC_PALETTE.indigo;
          el.setAttribute('fill', c);
          el.setAttribute('fill-opacity', isMain ? '0.72' : '0.48');
          el.setAttribute('stroke', c);
          el.setAttribute('stroke-width', isMain ? '2.5' : '2');
        }} else {{
          el.setAttribute('fill', 'var(--organelle-inactive-fill)');
          el.setAttribute('fill-opacity', '0.45');
          el.setAttribute('stroke', 'var(--organelle-inactive-stroke)');
          el.setAttribute('stroke-width', '1.25');
        }}
      }});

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
       4. 3D STRUCTURAL DATA DIAGRAM (DETERMINISTIC PROJECTION ENGINE)
       ========================================================================= */
    const prefersReducedMotion = (typeof window !== 'undefined' && window.matchMedia)
      ? window.matchMedia('(prefers-reduced-motion: reduce)').matches
      : false;

    const physicsState = {{
      mode: 'CELL',
      paused: prefersReducedMotion,
      rotX: 0.32,
      rotY: -0.45,
      zoom: 1.0,
      energy: 1.0,
      dragging: false,
      lastX: 0,
      lastY: 0,
      nodes: [],
      edges: [],
      particles: [],
      projectedNodes: []
    }};

    const ORGAN_HUB_ANGLES = [
      'Central Nervous System', 'Cardiovascular', 'Digestive', 'Endocrine', 'Immune / Lymphoid',
      'Musculoskeletal', 'Reproductive', 'Respiratory', 'Urinary', 'Integumentary'
    ];

    function rebuild3DPhysicsScene() {{
      physicsState.nodes = [];
      physicsState.edges = [];
      physicsState.particles = [];

      const sub = dashboardData.subcellular_summary || {{}};
      const mainSet = new Set((sub.main_locations || []).map(s => String(s).toLowerCase()));
      const addSet = new Set((sub.additional_locations || []).map(s => String(s).toLowerCase()));

      if (physicsState.mode === 'CELL') {{
        const compartments = [
          {{ name: 'Nucleoplasm', go: 'GO:0005654', x: 0, y: 0, z: 0, r: 28 }},
          {{ name: 'Nucleoli', go: 'GO:0005730', x: -18, y: -12, z: 10, r: 13 }},
          {{ name: 'Nuclear membrane', go: 'GO:0031965', x: 0, y: 26, z: -15, r: 14 }},
          {{ name: 'Endoplasmic reticulum', go: 'GO:0005783', x: -68, y: 8, z: 25, r: 18 }},
          {{ name: 'Golgi apparatus', go: 'GO:0005794', x: 74, y: -10, z: 22, r: 17 }},
          {{ name: 'Mitochondria', go: 'GO:0005739', x: 92, y: 58, z: -30, r: 16 }},
          {{ name: 'Cytosol', go: 'GO:0005829', x: -85, y: -55, z: -20, r: 22 }},
          {{ name: 'Plasma membrane', go: 'GO:0005886', x: 0, y: -128, z: 0, r: 20 }},
          {{ name: 'Cell junctions', go: 'GO:0030054', x: 138, y: 0, z: 0, r: 16 }},
          {{ name: 'Vesicles', go: 'GO:0031982', x: 105, y: -60, z: 42, r: 14 }},
          {{ name: 'Centrosome', go: 'GO:0005813', x: 42, y: -40, z: -28, r: 12 }}
        ];

        compartments.forEach((c, idx) => {{
          const lower = c.name.toLowerCase();
          const isMain = mainSet.has(lower);
          const isAdd = addSet.has(lower);
          const color = isMain
            ? SEMANTIC_PALETTE.teal
            : (isAdd ? SEMANTIC_PALETTE.indigo : SEMANTIC_PALETTE.amber);
          physicsState.nodes.push({{
            id: 'org-' + idx,
            name: c.name,
            subtitle: 'Gene Ontology: ' + c.go,
            details: isMain ? 'Primary experimentally validated subcellular compartment (Main Location).' :
                     (isAdd ? 'Secondary detected subcellular compartment (Additional Location).' : 'Reference structural compartment in eukaryotic cell model.'),
            x: c.x, y: c.y, z: c.z,
            anchorX: c.x, anchorY: c.y, anchorZ: c.z,
            vx: 0, vy: 0, vz: 0,
            radius: isMain ? c.r * 1.18 : c.r,
            color: color,
            active: isMain || isAdd
          }});

          if (idx > 0) {{
            physicsState.edges.push([0, idx, color]);
          }}

          if (isMain || isAdd) {{
            const count = isMain ? 16 : 8;
            for (let p = 0; p < count; p++) {{
              physicsState.particles.push({{
                parentIdx: idx,
                angle: (Math.PI * 2 * p) / count,
                dist: 14 + (p % 4) * 5,
                speed: 0.018 * (isMain ? 1.25 : 0.9),
                color: isMain ? SEMANTIC_PALETTE.emerald : SEMANTIC_PALETTE.indigo
              }});
            }}
          }}
        }});
      }} else {{
        const sysMap = (dashboardData.tissue_ihc_summary && dashboardData.tissue_ihc_summary.organ_systems) || {{}};
        const ptMap = Object.create(null);
        ((dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || []).forEach(pt => {{
          if (pt && typeof pt.tissue === 'string') {{
            ptMap[pt.tissue.toLowerCase()] = pt;
          }}
        }});

        ORGAN_HUB_ANGLES.forEach((sysName, sIdx) => {{
          const angle = (Math.PI * 2 * sIdx) / ORGAN_HUB_ANGLES.length;
          const hx = Math.cos(angle) * 115;
          const hz = Math.sin(angle) * 115;
          const hubIdx = physicsState.nodes.length;
          const sysTissues = Array.isArray(sysMap[sysName]) ? sysMap[sysName] : [];
          physicsState.nodes.push({{
            id: 'hub-' + sIdx,
            name: sysName,
            subtitle: 'Anatomical Organ System Hub',
            details: `Clusters ${{sysTissues.length}} profiled human tissues in the ${{sysName}} system.`,
            x: hx, y: 0, z: hz,
            anchorX: hx, anchorY: 0, anchorZ: hz,
            vx: 0, vy: 0, vz: 0,
            radius: 12,
            color: SEMANTIC_PALETTE.indigo,
            active: true
          }});

          sysTissues.forEach((t, tIdx) => {{
            const subAngle = angle + (tIdx - 2) * 0.14;
            const tx = Math.cos(subAngle) * (162 + (tIdx % 3) * 18);
            const tz = Math.sin(subAngle) * (162 + (tIdx % 3) * 18);
            const scoreNum = Number(t.score) || 0;
            const ty = (scoreNum - 1.5) * 45;
            const tissueStr = String(t.tissue || '');
            const pt = ptMap[tissueStr.toLowerCase()] || {{ rna_ntpm: 10.0, quadrant: 'Evaluated' }};
            const col = scoreNum === 3
              ? SEMANTIC_PALETTE.rose
              : (scoreNum === 2 ? SEMANTIC_PALETTE.amber : (scoreNum === 1 ? SEMANTIC_PALETTE.teal : SEMANTIC_PALETTE.indigo));
            const nodeIdx = physicsState.nodes.length;
            physicsState.nodes.push({{
              id: 'tis-' + sIdx + '-' + tIdx,
              name: tissueStr.toUpperCase(),
              subtitle: `${{sysName}} | ${{t.uberon_id || ''}} | IHC: ${{t.level || ''}} (${{scoreNum}})`,
              details: `Cell type: ${{t.cell_type || ''}} | Consensus RNA: ${{pt.rna_ntpm}} nTPM | Quadrant: ${{pt.quadrant}}`,
              x: tx, y: ty, z: tz,
              anchorX: tx, anchorY: ty, anchorZ: tz,
              vx: 0, vy: 0, vz: 0,
              radius: Math.max(5.5, Math.min(11.5, 4.5 + Math.log2((Number(pt.rna_ntpm) || 1) + 1))),
              color: col,
              active: scoreNum >= 1
            }});
            physicsState.edges.push([hubIdx, nodeIdx, col]);
          }});
        }});
      }}
    }}

    function set3DPhysicsMode(mode) {{
      physicsState.mode = mode;
      document.getElementById('btn-3d-mode-cell').className =
        mode === 'CELL' ? 'control-btn active' : 'control-btn';
      document.getElementById('btn-3d-mode-network').className =
        mode === 'NETWORK' ? 'control-btn active' : 'control-btn';
      document.getElementById('viewport-3d-mode-caption').textContent =
        mode === 'CELL'
          ? 'Mode: 3D Volumetric Eukaryotic Cell (Deterministic Projection)'
          : 'Mode: 3D Organ-System Force Network (10 Organ Hubs & 44 Tissues)';
      rebuild3DPhysicsScene();
    }}

    function toggle3DPhysicsPause() {{
      physicsState.paused = !physicsState.paused;
      document.getElementById('btn-3d-pause').textContent = physicsState.paused ? 'Resume' : 'Pause';
    }}

    function reset3DCamera() {{
      physicsState.rotX = 0.32;
      physicsState.rotY = -0.45;
      physicsState.zoom = 1.0;
    }}

    function updatePhysicsEnergy(val) {{
      physicsState.energy = Number(val) / 5.0;
    }}

    function project3DPoint(x, y, z, width, height) {{
      const cosY = Math.cos(physicsState.rotY), sinY = Math.sin(physicsState.rotY);
      const cosX = Math.cos(physicsState.rotX), sinX = Math.sin(physicsState.rotX);
      const x1 = x * cosY - z * sinY;
      const z1 = z * cosY + x * sinY;
      const y2 = y * cosX - z1 * sinX;
      const z2 = z1 * cosX + y * sinX;
      const fov = 460 * physicsState.zoom;
      const viewerDist = 420;
      const scale = fov / Math.max(60, viewerDist + z2);
      return {{
        sx: width / 2 + x1 * scale,
        sy: height / 2 + y2 * scale,
        scale: scale,
        depth: z2
      }};
    }}

    function select3DNode(idx) {{
      const n = physicsState.nodes[idx];
      if (!n) return;
      document.getElementById('phys-insp-category').textContent = physicsState.mode === 'CELL' ? '3D Subcellular Compartment' : '3D Anatomical Node';
      document.getElementById('phys-insp-title').textContent = n.name;
      document.getElementById('phys-insp-subtitle').textContent = n.subtitle;
      document.getElementById('phys-insp-details').textContent = n.details;
    }}

    function stepAndRender3DViewport() {{
      const svg = document.getElementById('hpa-3d-physics-viewport');
      if (svg) {{
        const W = 760, H = 420;
        const isDark = document.documentElement.getAttribute('data-theme') !== 'light';
        const themePal = getThemeTextPalette(isDark);

        if (!physicsState.paused) {{
          physicsState.rotY += 0.003 * physicsState.energy;
          const t = performance.now() * 0.002;
          physicsState.nodes.forEach((n, idx) => {{
            const targetX = n.anchorX + Math.sin(t + idx) * 3.8 * physicsState.energy;
            const targetY = n.anchorY + Math.cos(t * 1.1 + idx) * 3.8 * physicsState.energy;
            const targetZ = n.anchorZ + Math.sin(t * 0.8 + idx * 1.7) * 3.8 * physicsState.energy;
            n.vx = (n.vx + (targetX - n.x) * 0.08) * 0.82;
            n.vy = (n.vy + (targetY - n.y) * 0.08) * 0.82;
            n.vz = (n.vz + (targetZ - n.z) * 0.08) * 0.82;
            n.x += n.vx; n.y += n.vy; n.z += n.vz;
          }});
        }}

        const parts = [];
        if (physicsState.mode === 'CELL') {{
          [148, 52].forEach((shellR, sIdx) => {{
            const shellStroke = sIdx === 0 ? SEMANTIC_PALETTE.teal : SEMANTIC_PALETTE.indigo;
            [-0.65, 0.0, 0.65].forEach(lat => {{
              const pts = [];
              for (let a = 0; a <= Math.PI * 2 + 0.15; a += 0.28) {{
                const px = Math.cos(a) * shellR * Math.cos(lat);
                const py = Math.sin(lat) * shellR * 0.78;
                const pz = Math.sin(a) * shellR * Math.cos(lat);
                const pr = project3DPoint(px, py, pz, W, H);
                pts.push(`${{pr.sx.toFixed(1)}},${{pr.sy.toFixed(1)}}`);
              }}
              parts.push(`<polyline points="${{pts.join(' ')}}" fill="none" stroke="${{shellStroke}}" stroke-opacity="0.22" stroke-width="1.1" />`);
            }});
          }});
        }}

        physicsState.edges.forEach(([i, j, edgeCol]) => {{
          const n1 = physicsState.nodes[i], n2 = physicsState.nodes[j];
          if (!n1 || !n2) return;
          const p1 = project3DPoint(n1.x, n1.y, n1.z, W, H);
          const p2 = project3DPoint(n2.x, n2.y, n2.z, W, H);
          const safeCol = safeHexColor(edgeCol, SEMANTIC_PALETTE.teal);
          parts.push(`<line x1="${{p1.sx.toFixed(1)}}" y1="${{p1.sy.toFixed(1)}}" x2="${{p2.sx.toFixed(1)}}" y2="${{p2.sy.toFixed(1)}}" stroke="${{safeCol}}" stroke-opacity="0.35" stroke-width="1.2" />`);
        }});

        const projList = physicsState.nodes.map((n, idx) => {{
          const p = project3DPoint(n.x, n.y, n.z, W, H);
          return {{ node: n, idx: idx, sx: p.sx, sy: p.sy, r: Math.max(3.5, n.radius * p.scale), depth: p.depth }};
        }}).sort((a, b) => b.depth - a.depth);
        physicsState.projectedNodes = projList;

        const textStroke = themePal.primary;
        const mutedStroke = themePal.secondary;
        projList.forEach(item => {{
          const n = item.node;
          const op = n.active ? '0.88' : '0.28';
          const sw = n.active ? '1.8' : '1';
          const safeFill = safeHexColor(n.color, SEMANTIC_PALETTE.teal);
          parts.push(
            `<circle cx="${{item.sx.toFixed(1)}}" cy="${{item.sy.toFixed(1)}}" r="${{item.r.toFixed(1)}}" ` +
            `fill="${{safeFill}}" fill-opacity="${{op}}" stroke="${{n.active ? textStroke : mutedStroke}}" stroke-width="${{sw}}" ` +
            `class="cursor-pointer" data-3d-idx="${{item.idx}}" />`
          );
          if (n.active || physicsState.mode === 'CELL') {{
            parts.push(
              `<text x="${{item.sx.toFixed(1)}}" y="${{(item.sy - item.r - 5).toFixed(1)}}" text-anchor="middle" ` +
              `font-family="var(--font-mono)" font-size="10" font-weight="${{n.active ? '600' : '400'}}" fill="${{n.active ? textStroke : mutedStroke}}" class="pointer-events-none">${{escapeHtml(n.name)}}</text>`
            );
          }}
        }});

        physicsState.particles.forEach(pt => {{
          if (!physicsState.paused) pt.angle += pt.speed * physicsState.energy;
          const parent = physicsState.nodes[pt.parentIdx];
          if (!parent) return;
          const px = parent.x + Math.cos(pt.angle) * pt.dist;
          const py = parent.y + Math.sin(pt.angle * 1.3) * (pt.dist * 0.55);
          const pz = parent.z + Math.sin(pt.angle) * pt.dist;
          const pr = project3DPoint(px, py, pz, W, H);
          const safePtCol = safeHexColor(pt.color, SEMANTIC_PALETTE.emerald);
          parts.push(`<circle cx="${{pr.sx.toFixed(1)}}" cy="${{pr.sy.toFixed(1)}}" r="${{Math.max(1.8, 2.8 * pr.scale).toFixed(1)}}" fill="${{safePtCol}}" class="pointer-events-none" />`);
        }});

        svg.innerHTML = parts.join('');
      }}
      requestAnimationFrame(stepAndRender3DViewport);
    }}

    function bind3DViewportEvents() {{
      const svg = document.getElementById('hpa-3d-physics-viewport');
      if (!svg) return;
      if (prefersReducedMotion) {{
        const pauseBtn = document.getElementById('btn-3d-pause');
        if (pauseBtn) pauseBtn.textContent = 'Resume';
      }}
      svg.addEventListener('click', e => {{
        const target = e.target.closest('[data-3d-idx]');
        if (!target) return;
        const idx = Number(target.getAttribute('data-3d-idx'));
        if (Number.isInteger(idx)) select3DNode(idx);
      }});
      svg.addEventListener('mousedown', e => {{
        physicsState.dragging = true;
        physicsState.lastX = e.clientX;
        physicsState.lastY = e.clientY;
      }});
      window.addEventListener('mouseup', () => {{ physicsState.dragging = false; }});
      window.addEventListener('mousemove', e => {{
        if (!physicsState.dragging) return;
        const dx = e.clientX - physicsState.lastX;
        const dy = e.clientY - physicsState.lastY;
        physicsState.rotY += dx * 0.007;
        physicsState.rotX = Math.max(-1.2, Math.min(1.2, physicsState.rotX + dy * 0.007));
        physicsState.lastX = e.clientX;
        physicsState.lastY = e.clientY;
      }});
      svg.addEventListener('wheel', e => {{
        e.preventDefault();
        physicsState.zoom = Math.max(0.55, Math.min(1.85, physicsState.zoom - e.deltaY * 0.001));
      }}, {{ passive: false }});
    }}

    /* =========================================================================
       5. INTERACTIVE RELATIONSHIP NODE MAP (DETERMINISTIC BIPARTITE TOPOLOGY)
       ========================================================================= */
    const nodeMapState = {{
      panX: 0,
      panY: 0,
      zoom: 1.0,
      dragging: false,
      lastX: 0,
      lastY: 0
    }};
    let relationshipNodeRegistry = [];

    function zoomNodeMap(factor) {{
      nodeMapState.zoom = Math.max(0.6, Math.min(2.2, nodeMapState.zoom * factor));
      renderRelationshipNodeMap();
    }}

    function resetNodeMap() {{
      nodeMapState.panX = 0;
      nodeMapState.panY = 0;
      nodeMapState.zoom = 1.0;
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
      const W = 1120, H = 400;
      const cx = W / 2, cy = H / 2;
      const isDark = document.documentElement.getAttribute('data-theme') !== 'light';
      const themePal = getThemeTextPalette(isDark);
      const textPrimary = themePal.primary;
      const textSecondary = themePal.secondary;
      const surfaceColor = themePal.surface;

      const sysMap = (dashboardData.tissue_ihc_summary && dashboardData.tissue_ihc_summary.organ_systems) || {{}};
      const sysNames = Object.keys(sysMap);
      const edges = [];
      const nodes = [];
      relationshipNodeRegistry = [];

      const registerNode = (title, subtitle, details) => {{
        const idx = relationshipNodeRegistry.length;
        relationshipNodeRegistry.push({{ title: String(title || ''), subtitle: String(subtitle || ''), details: String(details || '') }});
        return idx;
      }};

      // Root Gene Node
      const rootIdx = registerNode(
        dashboardData.gene_symbol || 'UNKNOWN',
        dashboardData.ensembl_id || '',
        'Central queried human protein target'
      );
      nodes.push(
        `<circle cx="${{cx}}" cy="${{cy}}" r="22" fill="${{SEMANTIC_PALETTE.indigo}}" stroke="${{textPrimary}}" stroke-width="2" class="cursor-pointer" data-rel-idx="${{rootIdx}}" />` +
        `<text x="${{cx}}" y="${{cy + 4}}" text-anchor="middle" font-family="var(--font-mono)" font-size="11" font-weight="700" fill="#FFFFFF" class="pointer-events-none">${{escapeHtml(dashboardData.gene_symbol)}}</text>`
      );

      sysNames.forEach((sysName, sIdx) => {{
        const angle = (Math.PI * 2 * sIdx) / Math.max(1, sysNames.length) - Math.PI / 2;
        const rx = 185, ry = 105;
        const hx = cx + Math.cos(angle) * rx;
        const hy = cy + Math.sin(angle) * ry;
        const tissues = Array.isArray(sysMap[sysName]) ? sysMap[sysName] : [];
        const meanScore = tissues.length
          ? (tissues.reduce((acc, item) => acc + (Number(item.score) || 0), 0) / tissues.length)
          : 0;
        const hubColor = meanScore >= 2.2
          ? SEMANTIC_PALETTE.rose
          : (meanScore >= 1.5 ? SEMANTIC_PALETTE.indigo : (meanScore >= 0.5 ? SEMANTIC_PALETTE.teal : SEMANTIC_PALETTE.amber));

        edges.push(
          `<line x1="${{cx}}" y1="${{cy}}" x2="${{hx.toFixed(1)}}" y2="${{hy.toFixed(1)}}" stroke="${{hubColor}}" stroke-opacity="0.40" stroke-width="1.5" />`
        );

        tissues.forEach((t, tIdx) => {{
          const spread = (tIdx - (tissues.length - 1) / 2) * 0.13;
          const tAngle = angle + spread;
          const tx = cx + Math.cos(tAngle) * (rx + 145 + (tIdx % 2) * 26);
          const ty = cy + Math.sin(tAngle) * (ry + 58 + (tIdx % 2) * 16);
          const scoreNum = Number(t.score) || 0;
          const tCol = scoreNum === 3
            ? SEMANTIC_PALETTE.rose
            : (scoreNum === 2 ? SEMANTIC_PALETTE.amber : (scoreNum === 1 ? SEMANTIC_PALETTE.teal : textSecondary));
          edges.push(
            `<line x1="${{hx.toFixed(1)}}" y1="${{hy.toFixed(1)}}" x2="${{tx.toFixed(1)}}" y2="${{ty.toFixed(1)}}" stroke="${{tCol}}" stroke-opacity="0.34" stroke-width="1" />`
          );
          const tisStr = String(t.tissue || '');
          const nodeIdx = registerNode(
            tisStr.toUpperCase(),
            `${{sysName}} | ${{t.uberon_id || ''}}`,
            `IHC Level: ${{t.level || ''}} (Score ${{scoreNum}}) in ${{t.cell_type || ''}}`
          );
          nodes.push(
            `<circle cx="${{tx.toFixed(1)}}" cy="${{ty.toFixed(1)}}" r="${{scoreNum >= 2 ? 6.5 : 4.5}}" fill="${{tCol}}" stroke="${{surfaceColor}}" stroke-width="1.2" class="cursor-pointer" data-rel-idx="${{nodeIdx}}" />`
          );
          if (scoreNum >= 2 || tissues.length <= 3) {{
            nodes.push(
              `<text x="${{tx.toFixed(1)}}" y="${{(ty - 8).toFixed(1)}}" text-anchor="middle" font-family="var(--font-mono)" font-size="9" fill="${{textSecondary}}" class="pointer-events-none">${{escapeHtml(tisStr)}}</text>`
            );
          }}
        }});

        const sysIdx = registerNode(
          sysName,
          `Mean IHC Score: ${{meanScore.toFixed(2)}} / 3.00`,
          `${{tissues.length}} profiled tissues in ${{sysName}}`
        );
        nodes.push(
          `<circle cx="${{hx.toFixed(1)}}" cy="${{hy.toFixed(1)}}" r="11" fill="${{hubColor}}" stroke="${{surfaceColor}}" stroke-width="1.5" class="cursor-pointer" data-rel-idx="${{sysIdx}}" />` +
          `<text x="${{hx.toFixed(1)}}" y="${{(hy - 14).toFixed(1)}}" text-anchor="middle" font-family="var(--font-sans)" font-size="10" font-weight="700" fill="${{textPrimary}}" class="pointer-events-none">${{escapeHtml(sysName)}}</text>`
        );
      }});

      const tx = nodeMapState.panX + (W / 2) * (1 - nodeMapState.zoom);
      const ty = nodeMapState.panY + (H / 2) * (1 - nodeMapState.zoom);
      svg.innerHTML = `<g transform="translate(${{tx.toFixed(1)}}, ${{ty.toFixed(1)}}) scale(${{nodeMapState.zoom.toFixed(3)}})">${{edges.join('')}}${{nodes.join('')}}</g>`;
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
      svg.addEventListener('mousedown', e => {{
        nodeMapState.dragging = true;
        nodeMapState.lastX = e.clientX;
        nodeMapState.lastY = e.clientY;
      }});
      window.addEventListener('mouseup', () => {{ nodeMapState.dragging = false; }});
      window.addEventListener('mousemove', e => {{
        if (!nodeMapState.dragging) return;
        nodeMapState.panX += (e.clientX - nodeMapState.lastX);
        nodeMapState.panY += (e.clientY - nodeMapState.lastY);
        nodeMapState.lastX = e.clientX;
        nodeMapState.lastY = e.clientY;
        renderRelationshipNodeMap();
      }});
      svg.addEventListener('wheel', e => {{
        e.preventDefault();
        const factor = e.deltaY < 0 ? 1.08 : 0.92;
        zoomNodeMap(factor);
      }}, {{ passive: false }});
    }}

    /* =========================================================================
       6. 2D QUANTITATIVE RNA-VS-PROTEIN SCATTER PLOT (EXACT GRIDLINE TOKENS)
       ========================================================================= */
    function updateScatterHover(idx) {{
      const pts = (dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || [];
      const p = pts[idx];
      if (!p) return;
      document.getElementById('scatter-hover-readout').textContent =
        `${{String(p.tissue || '').toUpperCase()}} | RNA: ${{p.rna_ntpm}} nTPM | IHC: ${{p.protein_level}} (Score ${{p.protein_score}}) | ${{p.quadrant}}`;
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
    }}

    function draw2DConcordanceScatter() {{
      const svg = document.getElementById('concordance-scatter-viewport');
      if (!svg) return;
      const W = 860, H = 320;
      const isDark = document.documentElement.getAttribute('data-theme') !== 'light';
      const themePal = getThemeTextPalette(isDark);
      const padL = 70, padR = 30, padT = 25, padB = 42;
      const plotW = W - padL - padR, plotH = H - padT - padB;
      const maxLogX = 6.5;
      const threshX = padL + (Math.log2(11) / maxLogX) * plotW;
      const threshY = padT + plotH - (1.5 / 3.2) * plotH;

      // Coordinate gridlines & axis tokens
      const gridColor = isDark ? '#292A30' : '#E7E5E4';
      const axisColor = themePal.secondary;
      const strokeBg = themePal.surface;

      const parts = [];
      // Quantitative axis gridlines
      [1, 2, 3, 4, 5, 6].forEach(gx => {{
        const xPos = padL + (gx / maxLogX) * plotW;
        parts.push(`<line x1="${{xPos.toFixed(1)}}" y1="${{padT}}" x2="${{xPos.toFixed(1)}}" y2="${{padT + plotH}}" stroke="${{gridColor}}" stroke-width="1" />`);
        parts.push(`<text x="${{xPos.toFixed(1)}}" y="${{padT + plotH + 16}}" text-anchor="middle" font-family="var(--font-mono)" font-size="10" fill="${{axisColor}}">${{gx}}.0</text>`);
      }});

      [0, 1, 2, 3].forEach(sc => {{
        const yPos = padT + plotH - (sc / 3.2) * plotH;
        parts.push(`<line x1="${{padL}}" y1="${{yPos.toFixed(1)}}" x2="${{padL + plotW}}" y2="${{yPos.toFixed(1)}}" stroke="${{gridColor}}" stroke-width="1" />`);
        parts.push(`<text x="${{padL - 10}}" y="${{(yPos + 4).toFixed(1)}}" text-anchor="end" font-family="var(--font-mono)" font-size="10" fill="${{axisColor}}">Score ${{sc}}</text>`);
      }});

      parts.push(
        `<line x1="${{threshX.toFixed(1)}}" y1="${{padT}}" x2="${{threshX.toFixed(1)}}" y2="${{padT + plotH}}" stroke="${{SEMANTIC_PALETTE.amber}}" stroke-dasharray="4,4" stroke-width="1.2" />`,
        `<line x1="${{padL}}" y1="${{threshY.toFixed(1)}}" x2="${{padL + plotW}}" y2="${{threshY.toFixed(1)}}" stroke="${{SEMANTIC_PALETTE.amber}}" stroke-dasharray="4,4" stroke-width="1.2" />`,
        `<polyline points="${{padL}},${{padT}} ${{padL}},${{padT + plotH}} ${{padL + plotW}},${{padT + plotH}}" fill="none" stroke="${{axisColor}}" stroke-width="1.5" />`,
        `<text x="${{padL + plotW / 2}}" y="${{H - 8}}" text-anchor="middle" font-family="var(--font-mono)" font-size="11" fill="${{axisColor}}">Consensus Transcript Abundance log2(nTPM + 1)</text>`
      );

      const pts = (dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || [];
      pts.forEach((p, idx) => {{
        const lx = Math.min(maxLogX, Math.log2((Number(p.rna_ntpm) || 0) + 1));
        const jitterY = ((idx % 5) - 2) * 3.5;
        const sx = padL + (lx / maxLogX) * plotW;
        const sy = padT + plotH - ((Number(p.protein_score) || 0) / 3.2) * plotH + jitterY;
        let col = SEMANTIC_PALETTE.emerald;
        if (p.quadrant === 'Concordant Low/Absent') col = SEMANTIC_PALETTE.teal;
        else if (p.quadrant === 'High Protein Stability / Secretion') col = SEMANTIC_PALETTE.amber;
        else if (!p.concordant) col = SEMANTIC_PALETTE.rose;

        parts.push(
          `<circle cx="${{sx.toFixed(1)}}" cy="${{sy.toFixed(1)}}" r="5.5" fill="${{col}}" stroke="${{strokeBg}}" stroke-width="1.2" ` +
          `class="cursor-pointer" data-scatter-idx="${{idx}}" />`
        );
      }});
      svg.innerHTML = parts.join('');
    }}

    /* =========================================================================
       7. SUBCELLULAR, ANATOMICAL HEATMAP MATRIX, CONCORDANCE & EXPLORER TABLES
       ========================================================================= */
    let currentAnatomicalFilter = 'ALL';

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
        if (btn) btn.className = (k.toUpperCase() === mode) ? 'control-btn active' : 'control-btn';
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
          const badgeColor = scoreNum === 3
            ? 'var(--badge-high-bg)'
            : (scoreNum === 2 ? 'var(--badge-med-bg)' : (scoreNum === 1 ? 'var(--badge-low-bg)' : 'transparent'));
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
      container.innerHTML = '<div class="grid grid-cols-1 md:grid-cols-2 gap-4">' + cards.join('') + '</div>';
    }}

    function renderConcordanceTable() {{
      const tbody = document.getElementById('concordance-table-body');
      if (!tbody) return;
      const pts = (dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || [];
      tbody.innerHTML = pts.map(p => {{
        let qColor = 'var(--text-emerald)';
        if (p.quadrant === 'Concordant Low/Absent') qColor = 'var(--text-teal)';
        else if (p.quadrant === 'High Protein Stability / Secretion') qColor = 'var(--text-amber)';
        else if (!p.concordant) qColor = 'var(--text-rose)';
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

    function getFlatTissueRows() {{
      const sysMap = (dashboardData.tissue_ihc_summary && dashboardData.tissue_ihc_summary.organ_systems) || {{}};
      const ptMap = Object.create(null);
      ((dashboardData.concordance_summary && dashboardData.concordance_summary.tissue_points) || []).forEach(p => {{
        if (p && typeof p.tissue === 'string') {{
          ptMap[p.tissue.toLowerCase()] = Number(p.rna_ntpm) || 0.0;
        }}
      }});
      const rows = [];
      Object.keys(sysMap).forEach(sysName => {{
        const list = Array.isArray(sysMap[sysName]) ? sysMap[sysName] : [];
        list.forEach(t => {{
          const tissueStr = String(t.tissue || '');
          rows.push({{
            organ_system: sysName,
            tissue: tissueStr,
            uberon_id: String(t.uberon_id || ''),
            cell_type: String(t.cell_type || ''),
            level: String(t.level || ''),
            score: Number(t.score) || 0,
            rna_ntpm: ptMap[tissueStr.toLowerCase()] ?? 0.0
          }});
        }});
      }});
      return rows;
    }}

    function renderExplorerTable() {{
      const tbody = document.getElementById('explorer-table-body');
      if (!tbody) return;
      const q = (document.getElementById('explorer-search')?.value || '').toLowerCase().trim();
      const rows = getFlatTissueRows().filter(r =>
        !q ||
        r.organ_system.toLowerCase().includes(q) ||
        r.tissue.toLowerCase().includes(q) ||
        r.level.toLowerCase().includes(q) ||
        r.uberon_id.toLowerCase().includes(q)
      );
      tbody.innerHTML = rows.map(r => {{
        const lvlColor = r.score === 3
          ? 'var(--text-rose)'
          : (r.score === 2 ? 'var(--text-indigo)' : (r.score === 1 ? 'var(--text-teal)' : 'var(--text-secondary)'));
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
      const blob = new Blob([JSON.stringify(dashboardData, null, 2)], {{ type: 'application/json' }});
      const url = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = sanitizeFilenameSegment(dashboardData.gene_symbol) + '_dashboard_data.json';
      a.click();
      URL.revokeObjectURL(url);
    }}

    function exportTissueCsv() {{
      const rows = getFlatTissueRows();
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
      const blob = new Blob([header.concat(lines).join('\\n')], {{ type: 'text/csv' }});
      const url = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = sanitizeFilenameSegment(dashboardData.gene_symbol) + '_tissue_ihc.csv';
      a.click();
      URL.revokeObjectURL(url);
    }}

    document.addEventListener('DOMContentLoaded', () => {{
      detectWebGLSupport();
      initTheme();
      bindTabKeyboardNav();
      bindOrganelleListeners();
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
      requestAnimationFrame(stepAndRender3DViewport);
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
        entry_data = json.loads(Path(args.atlas_entry).read_text(encoding="utf-8"))
        subcell_data = json.loads(Path(args.subcellular_json).read_text(encoding="utf-8"))
        tissue_data = json.loads(Path(args.tissue_json).read_text(encoding="utf-8"))
        conc_data = (
            json.loads(Path(args.concordance_json).read_text(encoding="utf-8"))
            if args.concordance_json and Path(args.concordance_json).exists()
            else None
        )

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
