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

"""Anatomical IHC tissue expression grouping, numerical scoring, and heatmap rendering engine."""

from __future__ import annotations

import argparse
import functools
import html
import json
import logging
import math
from pathlib import Path
import re
import sys
from typing import Any, Dict, List, Optional

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("visualize_tissue_ihc")

SKILL_DIR = Path(__file__).resolve().parent.parent
MAPPING_PATH = SKILL_DIR / "references" / "tissue_organ_mapping.json"

SAFE_HEX_COLOR_RE = re.compile(r"^#[0-9a-fA-F]{6}$")

LEVEL_TO_SCORE: Dict[str, int] = {
    "high": 3,
    "medium": 2,
    "low": 1,
    "not detected": 0,
}

SCORE_TO_LEVEL: Dict[int, str] = {
    3: "High",
    2: "Medium",
    1: "Low",
    0: "Not detected",
}

TEXT_VAR_BY_COLOR: Dict[str, str] = {
    "#E11D48": "var(--text-rose, #BE123C)",
    "#4F46E5": "var(--text-indigo, #4F46E5)",
    "#0D9488": "var(--text-teal, #0F766E)",
    "#787774": "var(--text-secondary, #57534E)",
}

BADGE_BG_BY_SCORE: Dict[int, str] = {
    3: "var(--badge-high-bg, #E11D48)",
    2: "var(--badge-med-bg, #4F46E5)",
    1: "var(--badge-low-bg, #0F766E)",
}

# Heatmap concentration color transition:
# Surface Background (Not detected) -> Vibrant Teal (#0D9488) -> Vivid Indigo (#4F46E5) -> Deep Rose (#E11D48)
BADGE_COLORS: Dict[str, str] = {
    "High": "#E11D48",
    "Medium": "#4F46E5",
    "Low": "#0D9488",
    "Not detected": "#787774",
}

CANONICAL_ORGAN_SYSTEMS: List[str] = [
    "Central Nervous System",
    "Cardiovascular",
    "Digestive",
    "Endocrine",
    "Immune / Lymphoid",
    "Musculoskeletal",
    "Reproductive",
    "Respiratory",
    "Urinary",
    "Integumentary",
]


@functools.lru_cache(maxsize=1)
def _load_cached_tissue_mapping() -> tuple[Dict[str, Dict[str, str]], Dict[str, Dict[str, str]]]:
    try:
        mapping = json.loads(MAPPING_PATH.read_text(encoding="utf-8-sig"))
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"Tissue organ mapping file not found: {MAPPING_PATH}") from exc
    return mapping, {k.lower(): v for k, v in mapping.items()}


def load_tissue_mapping() -> Dict[str, Dict[str, str]]:
    """Load standardized tissue-to-organ-system ontology from references/."""
    return {k: dict(v) for k, v in _load_cached_tissue_mapping()[0].items()}


def _system_color_for_score(mean_score: float) -> str:
    if mean_score >= 2.2:
        return "#E11D48"
    if mean_score >= 1.5:
        return "#4F46E5"
    if mean_score >= 0.5:
        return "#0D9488"
    return "#787774"


def _coerce_tissue_score(raw_score: Any) -> int:
    if isinstance(raw_score, bool):
        raise ValueError("Tissue score must be an integer in [0, 3], got bool.")
    if isinstance(raw_score, int):
        return max(0, min(3, raw_score))
    if isinstance(raw_score, float) and math.isfinite(raw_score) and raw_score.is_integer():
        return max(0, min(3, int(raw_score)))
    if isinstance(raw_score, str) and raw_score.strip().isdigit():
        return max(0, min(3, int(raw_score.strip())))
    return 0


def _render_tissue_row(tissue: Dict[str, Any]) -> str:
    if not isinstance(tissue, dict):
        return ""
    t_name = html.escape(str(tissue.get("tissue") or ""), quote=True)
    u_id = html.escape(str(tissue.get("uberon_id") or "UBERON:0000479"), quote=True)
    c_type = html.escape(str(tissue.get("cell_type") or "not specified"), quote=True)
    scr = _coerce_tissue_score(tissue.get("score", 0))
    lvl = html.escape(str(tissue.get("level") or SCORE_TO_LEVEL.get(scr, "Not detected")), quote=True)
    if scr == 0:
        badge_html = (
            f'<span class="px-2 py-0.5 rounded font-mono text-xs" '
            f'style="border: 1px solid var(--control-border, #76726D); color: var(--text-secondary, #57534E);">'
            f'[{lvl.upper()}] ({scr})</span>'
        )
    else:
        badge_bg = BADGE_BG_BY_SCORE.get(scr, "var(--badge-low-bg, #0F766E)")
        badge_html = (
            f'<span class="px-2 py-0.5 rounded font-mono font-semibold text-xs" '
            f'style="background-color:{badge_bg}; color:#FFFFFF;">[{lvl.upper()}] ({scr})</span>'
        )
    return (
        f'<div class="flex items-center justify-between py-2 border-b text-xs" style="border-color: var(--border-color);">'
        f'<div><span class="font-semibold capitalize">{t_name}</span> '
        f'<span class="font-mono" style="color: var(--text-secondary);">({u_id}, {c_type})</span></div>'
        f'{badge_html}</div>'
    )


def analyze_tissue_ihc(
    raw_ihc: Dict[str, Any],
    mapping: Optional[Dict[str, Dict[str, str]]] = None,
) -> Dict[str, Any]:
    """Group normal human tissues into 10 organ systems and compute quantitative IHC scores."""
    if not isinstance(raw_ihc, dict):
        raise ValueError("Tissue IHC input must be a JSON object.")
    if mapping is None:
        organ_map_lower = _load_cached_tissue_mapping()[1]
    else:
        organ_map_lower = {k.lower(): v for k, v in mapping.items()}

    tissues_list = raw_ihc.get("tissues", [])
    if not isinstance(tissues_list, list):
        raise ValueError("Tissue IHC 'tissues' field must be a list.")
    organ_systems: Dict[str, List[Dict[str, Any]]] = {sys_name: [] for sys_name in CANONICAL_ORGAN_SYSTEMS}

    deduped: Dict[str, Dict[str, Any]] = {}
    for entry in tissues_list:
        if not isinstance(entry, dict):
            continue
        raw_tissue = entry.get("tissue")
        if raw_tissue is None:
            continue
        tissue_name = str(raw_tissue).strip()
        if not tissue_name:
            continue
        raw_lvl_val = entry.get("level")
        raw_level = str(raw_lvl_val).strip() if raw_lvl_val is not None else "Not detected"
        score = LEVEL_TO_SCORE.get(raw_level.lower(), 0)
        canonical_level = SCORE_TO_LEVEL[score]
        raw_cell = entry.get("cell_type")
        cell_type = str(raw_cell).strip() if raw_cell is not None and str(raw_cell).strip() else "glandular cells"
        t_key = tissue_name.lower()
        existing = deduped.get(t_key)
        if existing is None or score > existing["score"]:
            deduped[t_key] = {
                "tissue": tissue_name,
                "level": canonical_level,
                "score": score,
                "cell_type": cell_type,
            }

    counts = {
        "High": 0,
        "Medium": 0,
        "Low": 0,
        "Not detected": 0,
    }

    for t_key, item in deduped.items():
        tissue_name = item["tissue"]
        canonical_level = item["level"]
        score = item["score"]
        counts[canonical_level] += 1

        meta = organ_map_lower.get(t_key, {
            "organ_system": "Other / Unmapped",
            "organ": t_key,
            "color": "#787774",
            "uberon_id": "UBERON:0000479",
        })
        sys_name = meta.get("organ_system", "Other / Unmapped")
        if sys_name not in organ_systems:
            organ_systems[sys_name] = []

        organ_systems[sys_name].append({
            "tissue": tissue_name,
            "organ": meta.get("organ", tissue_name),
            "level": canonical_level,
            "score": score,
            "cell_type": item["cell_type"],
            "uberon_id": meta.get("uberon_id", "UBERON:0000479"),
            "color": meta.get("color", "#787774"),
            "badge_color": BADGE_COLORS[canonical_level],
        })

    organ_system_metrics: Dict[str, Dict[str, Any]] = {}
    non_empty_systems: Dict[str, List[Dict[str, Any]]] = {}
    for sys_name, items in organ_systems.items():
        if not items:
            continue
        items_sorted = sorted(items, key=lambda x: (-x["score"], x["tissue"]))
        non_empty_systems[sys_name] = items_sorted
        mean_score = round(sum(float(i["score"]) for i in items_sorted) / len(items_sorted), 2)
        max_score = max(i["score"] for i in items_sorted)
        sys_color = _system_color_for_score(mean_score)
        organ_system_metrics[sys_name] = {
            "organ_system": sys_name,
            "tissue_count": len(items_sorted),
            "organ_score": mean_score,
            "max_score": max_score,
            "system_color": sys_color,
        }

    ranked_systems = sorted(
        organ_system_metrics.values(),
        key=lambda m: (-m["organ_score"], -m["tissue_count"], m["organ_system"]),
    )

    return {
        "ensembl_id": raw_ihc.get("ensembl_id", ""),
        "gene_symbol": raw_ihc.get("gene_symbol", ""),
        "verification": raw_ihc.get("verification", "Approved"),
        "total_tissues_profiled": sum(counts.values()),
        "high_expression_count": counts["High"],
        "medium_expression_count": counts["Medium"],
        "low_expression_count": counts["Low"],
        "not_detected_count": counts["Not detected"],
        "organ_systems": non_empty_systems,
        "organ_system_scores": {m["organ_system"]: m["organ_score"] for m in ranked_systems},
        "ranked_organ_systems": ranked_systems,
    }


def render_tissue_ihc_html(summary: Dict[str, Any]) -> str:
    """Render single-level bento cells and flat row dividers for anatomical IHC scores."""
    if not isinstance(summary, dict):
        raise ValueError("Tissue IHC summary must be a JSON object.")
    cards_html: List[str] = []
    organ_systems = summary.get("organ_systems")
    if organ_systems is None:
        organ_systems = {}
    if not isinstance(organ_systems, dict):
        raise ValueError("Tissue IHC summary 'organ_systems' must be a JSON object.")

    ranked_meta = summary.get("ranked_organ_systems")
    if ranked_meta is None:
        synthesized: List[Dict[str, Any]] = []
        for sys_name, sys_items in organ_systems.items():
            if not isinstance(sys_items, list) or not sys_items:
                continue
            valid_items = [t for t in sys_items if isinstance(t, dict)]
            if not valid_items:
                continue
            mean_score = round(sum(float(_coerce_tissue_score(i.get("score", 0))) for i in valid_items) / len(valid_items), 2)
            synthesized.append({
                "organ_system": sys_name,
                "tissue_count": len(valid_items),
                "organ_score": mean_score,
                "system_color": _system_color_for_score(mean_score),
            })
        ranked_meta = sorted(
            synthesized,
            key=lambda m: (-m["organ_score"], -m["tissue_count"], str(m["organ_system"])),
        )
    elif not isinstance(ranked_meta, list):
        raise ValueError("Tissue IHC summary 'ranked_organ_systems' must be a list.")

    for sys_meta in ranked_meta:
        if not isinstance(sys_meta, dict) or "organ_system" not in sys_meta:
            continue
        sys_name = sys_meta["organ_system"]
        raw_score = sys_meta.get("organ_score", 0.0)
        if isinstance(raw_score, bool) or raw_score is None:
            raise ValueError("organ_score must be a finite number.")
        organ_score = float(raw_score)
        if not math.isfinite(organ_score):
            raise ValueError("organ_score must be a finite number.")
        raw_color = str(sys_meta.get("system_color", "#787774")).strip()
        sys_color = raw_color.upper() if SAFE_HEX_COLOR_RE.match(raw_color) else "#787774"
        sys_text_color = TEXT_VAR_BY_COLOR.get(sys_color, "var(--text-teal, #0F766E)")
        tissues = organ_systems.get(sys_name, [])
        if not isinstance(tissues, list):
            tissues = []
        pct = max(0, min(100, int(round((organ_score / 3.0) * 100))))
        rows_html = "".join(_render_tissue_row(t) for t in tissues)

        cards_html.append(
            f'<div class="organ-system-card dashboard-card p-4">'
            f'<div class="flex items-center justify-between mb-2">'
            f'<span class="font-bold text-sm" style="color:{sys_text_color}">{html.escape(str(sys_name), quote=True)}</span>'
            f'<span class="text-xs font-mono" style="color: var(--text-secondary);">'
            f'Mean Score: {organ_score:.2f} / 3.00</span></div>'
            f'<div class="w-full h-2 rounded overflow-hidden mb-3" style="background-color: var(--bg-page); border: 1px solid var(--border-color);">'
            f'<div class="h-full" style="width:{pct}%;background-color:{sys_color}"></div></div>'
            f'<div>{rows_html}</div>'
            f'</div>'
        )

    return (
        '<div class="anatomical-ihc-atlas grid grid-cols-1 md:grid-cols-2 gap-4">'
        + "".join(cards_html)
        + "</div>"
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="visualize_tissue_ihc.py",
        description="Group normal tissue IHC staining into 10 anatomical systems and compute stain scores.",
    )
    parser.add_argument("--input_json", "-i", type=str, required=True, help="Path to tissue IHC JSON file.")
    parser.add_argument("--output_html", type=str, required=True, help="Output path for anatomical IHC HTML snippet.")
    parser.add_argument("--output_json", type=str, required=True, help="Output path for enriched organ-system JSON.")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
        in_path = Path(args.input_json)
        try:
            raw_ihc = json.loads(in_path.read_text(encoding="utf-8-sig"))
        except FileNotFoundError as exc:
            raise FileNotFoundError(f"Input tissue IHC JSON file not found: {in_path}") from exc
        summary = analyze_tissue_ihc(raw_ihc)
        html_snippet = render_tissue_ihc_html(summary)

        out_json_path = Path(args.output_json)
        out_json_path.parent.mkdir(parents=True, exist_ok=True)
        out_json_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")

        out_html_path = Path(args.output_html)
        out_html_path.parent.mkdir(parents=True, exist_ok=True)
        out_html_path.write_text(html_snippet + "\n", encoding="utf-8")

        logger.info("Saved anatomical IHC summary to %s and HTML snippet to %s", out_json_path, out_html_path)
        return 0
    except Exception as exc:
        logger.error("Tissue IHC visualization failed: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
