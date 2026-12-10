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

"""Subcellular organelle localization enrichment and interactive SVG cell map generator."""

from __future__ import annotations

import argparse
import html
import json
import logging
from pathlib import Path
import re
import sys
from typing import Any, Dict, List, Optional

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("visualize_subcellular")

SKILL_DIR = Path(__file__).resolve().parent.parent
ONTOLOGY_PATH = SKILL_DIR / "references" / "subcellular_ontology.json"


def load_subcellular_ontology() -> Dict[str, Dict[str, str]]:
    """Load the subcellular compartment ontology mapping from references/."""
    if not ONTOLOGY_PATH.exists():
        raise FileNotFoundError(f"Subcellular ontology file missing at {ONTOLOGY_PATH}")
    return json.loads(ONTOLOGY_PATH.read_text(encoding="utf-8"))


def _normalize_locations(val: Any) -> List[str]:
    """Normalize subcellular location list or semicolon/comma-delimited string."""
    if isinstance(val, list):
        return [str(s).strip() for s in val if str(s).strip()]
    if isinstance(val, str) and val.strip():
        return [s.strip() for s in re.split(r"[;,]", val) if s.strip()]
    return []


def enrich_subcellular_data(
    raw_data: Dict[str, Any],
    ontology: Optional[Dict[str, Dict[str, str]]] = None,
) -> Dict[str, Any]:
    """Match detected main and additional subcellular locations against GO and SVG ontology."""
    if not isinstance(raw_data, dict):
        raise ValueError("Subcellular input must be a JSON object.")
    ont = load_subcellular_ontology() if ontology is None else ontology
    ont_case_map = {k.lower(): (k, v) for k, v in ont.items()}

    main_locs = _normalize_locations(raw_data.get("main_locations") or raw_data.get("Subcellular main location") or [])
    add_locs = _normalize_locations(raw_data.get("additional_locations") or raw_data.get("Subcellular additional location") or [])
    raw_all_locs = _normalize_locations(raw_data.get("locations_all") or raw_data.get("Subcellular location") or [])
    if not raw_all_locs:
        raw_all_locs = main_locs + add_locs

    seen_keys: set[str] = set()
    all_locs: List[str] = []
    for loc in raw_all_locs:
        loc_key = loc.lower()
        if loc_key not in seen_keys:
            seen_keys.add(loc_key)
            all_locs.append(loc)

    annotations: List[Dict[str, Any]] = []
    active_ids: List[str] = []
    main_set = {m.strip().lower() for m in main_locs}

    for loc in all_locs:
        loc_key = loc.strip().lower()
        loc_type = "Main" if loc_key in main_set else "Additional"
        semantic_color = "#0D9488" if loc_type == "Main" else "#4F46E5"
        if loc_key in ont_case_map:
            canonical_name, meta = ont_case_map[loc_key]
            svg_id = meta.get("svg_element_id", "cell-organelle-generic")
            if svg_id not in active_ids:
                active_ids.append(svg_id)
            annotations.append({
                "name": canonical_name,
                "localization_type": loc_type,
                "go_id": meta.get("go_id", "GO:0005575"),
                "category": meta.get("category", "Cellular Component"),
                "svg_element_id": svg_id,
                "color": semantic_color,
                "description": meta.get("description", "Eukaryotic subcellular compartment."),
            })
        else:
            safe_slug = re.sub(r"[^a-z0-9_-]", "-", loc_key).strip("-") or "generic"
            svg_id = f"cell-organelle-{safe_slug}"
            if svg_id not in active_ids:
                active_ids.append(svg_id)
            annotations.append({
                "name": loc,
                "localization_type": loc_type,
                "go_id": "GO:0005575",
                "category": "Other / Unclassified",
                "svg_element_id": svg_id,
                "color": semantic_color,
                "description": "Subcellular compartment annotated by the Human Protein Atlas.",
            })

    rna_agreement = raw_data.get("RNA_protein_agreement")
    rel_from_agreement = rna_agreement.get("reliability") if isinstance(rna_agreement, dict) else None
    reliability = raw_data.get("reliability") or rel_from_agreement or "Approved"

    return {
        "ensembl_id": raw_data.get("ensembl_id") or raw_data.get("Ensembl", ""),
        "gene_symbol": raw_data.get("gene_symbol") or raw_data.get("Gene", ""),
        "reliability": reliability,
        "main_locations": list(main_locs),
        "additional_locations": list(add_locs),
        "locations_all": list(all_locs),
        "active_organelle_ids": active_ids,
        "annotations": annotations,
    }


def render_subcellular_svg(
    enriched: Dict[str, Any],
    ontology: Optional[Dict[str, Dict[str, str]]] = None,
) -> str:
    """Render a detailed, anatomical interactive SVG schematic of a human eukaryotic cell."""
    ont = load_subcellular_ontology() if ontology is None else ontology
    active_by_svg_id: Dict[str, Dict[str, Any]] = {}
    for ann in enriched.get("annotations", []):
        if not isinstance(ann, dict):
            continue
        svg_id = ann.get("svg_element_id")
        if not svg_id:
            continue
        existing = active_by_svg_id.get(svg_id)
        if existing is None or (
            existing.get("localization_type") != "Main"
            and ann.get("localization_type") == "Main"
        ):
            active_by_svg_id[svg_id] = ann

    def style_attrs(svg_id: str, default_name: str, is_stroke_only: bool = False) -> str:
        meta = next((v for k, v in ont.items() if v.get("svg_element_id") == svg_id), None)
        go_id = meta["go_id"] if meta else "GO:0005575"
        desc = meta["description"] if meta else "Eukaryotic cellular organelle."
        color = meta["color"] if meta else "#0D9488"

        if svg_id in active_by_svg_id:
            ann = active_by_svg_id[svg_id]
            loc_type = ann["localization_type"]
            if loc_type == "Main":
                fill_val = "none" if is_stroke_only else "url(#subcell-main-grad)"
                cls = "organelle-node organelle-active-main"
                stroke_attr = (
                    f'fill="{fill_val}" fill-opacity="0.82" stroke="#0D9488" '
                    'stroke-width="2.4" filter="url(#subcell-active-glow)"'
                )
            else:
                fill_val = "none" if is_stroke_only else "url(#subcell-add-grad)"
                cls = "organelle-node organelle-active-additional"
                stroke_attr = (
                    f'fill="{fill_val}" fill-opacity="0.62" stroke="#4F46E5" '
                    'stroke-width="2.1" stroke-dasharray="6,3.5" filter="url(#subcell-active-glow)"'
                )
        else:
            loc_type = "Not Detected"
            cls = "organelle-node organelle-inactive"
            fill_val = "none" if is_stroke_only else "url(#subcell-inactive-grad)"
            stroke_attr = (
                f'fill="{fill_val}" fill-opacity="0.52" '
                'stroke="var(--organelle-inactive-stroke, #787774)" stroke-width="1.35"'
            )

        safe_id = html.escape(str(svg_id), quote=True)
        safe_name = html.escape(str(default_name), quote=True)
        safe_go = html.escape(str(go_id), quote=True)
        safe_type = html.escape(str(loc_type), quote=True)
        safe_color = html.escape(str(color), quote=True)
        safe_desc = html.escape(str(desc), quote=True)
        aria_lbl = f"{safe_name} ({safe_go}) [{safe_type.upper()}]"
        return (
            f'id="{safe_id}" class="{cls}" tabindex="0" role="button" aria-label="{aria_lbl}" {stroke_attr} '
            f'data-name="{safe_name}" data-go="{safe_go}" '
            f'data-type="{safe_type}" data-color="{safe_color}" data-description="{safe_desc}"'
        )

    def build_callout(
        svg_id: str,
        label: str,
        side: str,
        y: int,
        anchor_x: int,
        anchor_y: int,
    ) -> str:
        meta = next((v for k, v in ont.items() if v.get("svg_element_id") == svg_id), None)
        go_id = html.escape(str(meta["go_id"] if meta else "GO:0005575"), quote=True)
        safe_id = html.escape(svg_id, quote=True)
        safe_lbl = html.escape(label, quote=True)
        ann = active_by_svg_id.get(svg_id)
        is_main = bool(ann and ann.get("localization_type") == "Main")
        is_add = bool(ann and ann.get("localization_type") != "Main")

        if is_main:
            pill_stroke = "var(--text-teal, #0F766E)"
            pill_sw = "1.8"
            badge_txt = " [MAIN]"
            lbl_color = "var(--text-teal, #0F766E)"
            dot_color = "#0D9488"
        elif is_add:
            pill_stroke = "var(--text-indigo, #4F46E5)"
            pill_sw = "1.6"
            badge_txt = " [ADD]"
            lbl_color = "var(--text-indigo, #4F46E5)"
            dot_color = "#4F46E5"
        else:
            pill_stroke = "var(--border-color, #E7E5E4)"
            pill_sw = "1.1"
            badge_txt = ""
            lbl_color = "var(--text-primary, #1C1917)"
            dot_color = "var(--organelle-inactive-stroke, #787774)"

        pill_w = 166
        pill_h = 34
        pill_x = 12 if side == "left" else (960 - 12 - pill_w)
        pill_y = y - pill_h // 2
        edge_x = pill_x + pill_w if side == "left" else pill_x
        elbow_x = edge_x + 22 if side == "left" else edge_x - 22
        text_x = pill_x + 10

        return (
            f'<g class="subcell-callout cursor-pointer" data-callout-for="{safe_id}">'
            f'<polyline points="{edge_x},{y} {elbow_x},{y} {anchor_x},{anchor_y}" '
            f'fill="none" stroke="{pill_stroke}" stroke-width="1.2" stroke-opacity="0.72" '
            f'stroke-dasharray="{"none" if (is_main or is_add) else "3,2.5"}" class="pointer-events-none" />'
            f'<circle cx="{anchor_x}" cy="{anchor_y}" r="3.2" fill="{dot_color}" stroke="var(--bg-surface, #FFFFFF)" stroke-width="1.2" class="pointer-events-none" />'
            f'<rect class="callout-pill-bg" x="{pill_x}" y="{pill_y}" width="{pill_w}" height="{pill_h}" rx="6" '
            f'fill="var(--bg-surface, #FFFFFF)" fill-opacity="0.94" stroke="{pill_stroke}" stroke-width="{pill_sw}" />'
            f'<text class="callout-title" x="{text_x}" y="{y - 1}" font-family="var(--font-sans, \'DM Sans\', sans-serif)" '
            f'font-size="10.5" font-weight="600" fill="{lbl_color}">{safe_lbl}{badge_txt}</text>'
            f'<text class="subcell-go-sublabel" x="{text_x}" y="{y + 11}" font-family="var(--font-mono, \'IBM Plex Mono\', monospace)" '
            f'font-size="8.8" fill="var(--text-secondary, #57534E)">{go_id}</text>'
            f'</g>'
        )

    # Nuclear pore rosettes around double nuclear envelope (cx=420, cy=300, rx=108, ry=92)
    import math as _math

    pore_elements: List[str] = []
    for p_idx in range(12):
        ang = (_math.pi * 2.0 * p_idx) / 12.0 + 0.15
        px = 420.0 + _math.cos(ang) * 107.0
        py = 300.0 + _math.sin(ang) * 91.0
        pore_elements.append(
            f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.1" fill="var(--bg-surface, #FFFFFF)" '
            'stroke="currentColor" stroke-width="1.2" class="pointer-events-none" />'
        )
    pores_svg = "".join(pore_elements)

    # Rough ER ribosome beads tracing the outer rough ER membrane curves
    ribo_coords = [
        (292, 224), (284, 240), (278, 258), (274, 276), (273, 295),
        (275, 314), (279, 333), (286, 352), (296, 369), (309, 384),
        (325, 396), (344, 404), (364, 409), (384, 411), (404, 410),
        (264, 256), (259, 278), (258, 300), (261, 323), (268, 345),
        (278, 366), (292, 385), (310, 401), (331, 413), (355, 421),
    ]
    ribosomes_svg = "".join(
        f'<circle cx="{rx}" cy="{ry}" r="1.8" fill="currentColor" fill-opacity="0.72" class="pointer-events-none" />'
        for rx, ry in ribo_coords
    )

    callouts_svg = "\n".join([
        # Left margin callouts (ordered top-to-bottom to match organelle Y, zero crossings)
        build_callout("cell-organelle-secreted", "Secreted Space", "left", 56, 255, 58),
        build_callout("cell-organelle-peroxisomes", "Peroxisomes", "left", 126, 355, 142),
        build_callout("cell-organelle-actin", "Actin Filaments", "left", 196, 290, 176),
        build_callout("cell-organelle-nucleoli", "Nucleoli", "left", 266, 390, 284),
        build_callout("cell-organelle-cell-junctions", "Cell Junctions", "left", 336, 219, 326),
        build_callout("cell-organelle-er", "Rough ER", "left", 406, 284, 386),
        build_callout("cell-organelle-lysosomes", "Lysosomes", "left", 476, 304, 434),
        build_callout("cell-organelle-plasma-membrane", "Plasma Membrane", "left", 546, 348, 514),
        # Right margin callouts (ordered top-to-bottom to match organelle Y, zero crossings)
        build_callout("cell-organelle-cytosol", "Cytosol", "right", 66, 636, 114),
        build_callout("cell-organelle-mitochondria", "Mitochondria", "right", 144, 628, 190),
        build_callout("cell-organelle-centrosome", "Centrosome", "right", 222, 546, 206),
        build_callout("cell-organelle-microtubules", "Microtubules", "right", 300, 672, 260),
        build_callout("cell-organelle-golgi", "Golgi Apparatus", "right", 378, 624, 314),
        build_callout("cell-organelle-vesicles", "Vesicles", "right", 456, 696, 360),
        build_callout("cell-organelle-nucleoplasm", "Nucleoplasm", "right", 534, 484, 344),
    ])

    svg = f"""<div class="subcellular-schematic-wrapper relative w-full">
  <svg id="hpa-subcellular-schematic-svg" viewBox="0 0 960 600" class="w-full h-auto select-none block" role="img" aria-label="Interactive Human Eukaryotic Cell Organelle Schematic">
    <defs>
      <radialGradient id="subcell-main-grad" cx="34%" cy="30%" r="72%">
        <stop offset="0%" stop-color="#2DD4BF" stop-opacity="0.95" />
        <stop offset="55%" stop-color="#0D9488" stop-opacity="0.82" />
        <stop offset="100%" stop-color="#0F766E" stop-opacity="0.92" />
      </radialGradient>
      <radialGradient id="subcell-add-grad" cx="34%" cy="30%" r="72%">
        <stop offset="0%" stop-color="#818CF8" stop-opacity="0.90" />
        <stop offset="55%" stop-color="#4F46E5" stop-opacity="0.72" />
        <stop offset="100%" stop-color="#3730A3" stop-opacity="0.85" />
      </radialGradient>
      <radialGradient id="subcell-inactive-grad" cx="35%" cy="28%" r="75%">
        <stop offset="0%" stop-color="var(--bg-surface, #FFFFFF)" stop-opacity="0.85" />
        <stop offset="100%" stop-color="var(--organelle-inactive-fill, #FAFAF9)" stop-opacity="0.55" />
      </radialGradient>
      <radialGradient id="subcell-cyto-depth" cx="46%" cy="44%" r="58%">
        <stop offset="0%" stop-color="#0D9488" stop-opacity="0.06" />
        <stop offset="70%" stop-color="#4F46E5" stop-opacity="0.03" />
        <stop offset="100%" stop-color="#0D9488" stop-opacity="0.09" />
      </radialGradient>
      <filter id="subcell-active-glow" x="-18%" y="-18%" width="136%" height="136%">
        <feGaussianBlur stdDeviation="3.2" result="blur" />
        <feMerge>
          <feMergeNode in="blur" />
          <feMergeNode in="SourceGraphic" />
        </feMerge>
      </filter>
    </defs>

    <g id="subcell-pan-zoom-group">
      <!-- Extracellular / Secreted Exocytosis Zone -->
      <g {style_attrs("cell-organelle-secreted", "Secreted")}>
        <path d="M 206,36 C 238,18 292,18 326,40 C 334,46 330,74 316,78 C 282,66 238,70 212,84 C 198,74 196,46 206,36 Z" />
        <circle cx="242" cy="52" r="5.5" fill="none" stroke="currentColor" stroke-width="1.3" class="pointer-events-none" />
        <circle cx="268" cy="44" r="4.5" fill="none" stroke="currentColor" stroke-width="1.3" class="pointer-events-none" />
        <circle cx="294" cy="54" r="5" fill="none" stroke="currentColor" stroke-width="1.3" class="pointer-events-none" />
        <path d="M 264,74 Q 266,60 268,52" fill="none" stroke="currentColor" stroke-width="1.2" stroke-dasharray="2.5,2" class="pointer-events-none" />
      </g>

      <!-- Plasma Membrane (Double Phospholipid Bilayer Outer Envelope) -->
      <g {style_attrs("cell-organelle-plasma-membrane", "Plasma membrane")}>
        <path d="M 272,112 C 344,72 596,68 676,118 C 742,160 756,238 748,322 C 740,410 704,480 628,512 C 544,548 394,548 312,508 C 238,472 212,396 214,306 C 216,222 224,142 272,112 Z" />
        <path d="M 280,120 C 348,82 590,78 668,126 C 730,166 744,240 736,320 C 728,404 694,470 622,501 C 542,536 398,536 318,498 C 248,464 224,392 226,306 C 228,226 236,148 280,120 Z"
              fill="none" stroke="currentColor" stroke-opacity="0.45" stroke-width="1.2" stroke-dasharray="4,3" class="pointer-events-none" />
      </g>

      <!-- Cytosol (Shaded Cytoplasmic Matrix) -->
      <g {style_attrs("cell-organelle-cytosol", "Cytosol")}>
        <path d="M 284,124 C 350,88 588,84 664,130 C 724,168 738,242 730,318 C 722,400 688,464 618,495 C 540,528 400,528 322,492 C 254,458 232,388 234,306 C 236,230 242,152 284,124 Z" />
        <path d="M 284,124 C 350,88 588,84 664,130 C 724,168 738,242 730,318 C 722,400 688,464 618,495 C 540,528 400,528 322,492 C 254,458 232,388 234,306 C 236,230 242,152 284,124 Z"
              fill="url(#subcell-cyto-depth)" stroke="none" class="pointer-events-none" />
      </g>

      <!-- Cell Junctions (Desmosome / Tight-Junction Transmembrane Plaques) -->
      <g {style_attrs("cell-organelle-cell-junctions", "Cell junctions")}>
        <rect x="208" y="294" width="22" height="32" rx="4" />
        <line x1="204" y1="302" x2="234" y2="302" stroke="currentColor" stroke-width="1.4" class="pointer-events-none" />
        <line x1="204" y1="310" x2="234" y2="310" stroke="currentColor" stroke-width="1.4" class="pointer-events-none" />
        <line x1="204" y1="318" x2="234" y2="318" stroke="currentColor" stroke-width="1.4" class="pointer-events-none" />
        <rect x="209" y="336" width="22" height="28" rx="4" />
        <line x1="205" y1="345" x2="235" y2="345" stroke="currentColor" stroke-width="1.4" class="pointer-events-none" />
        <line x1="205" y1="355" x2="235" y2="355" stroke="currentColor" stroke-width="1.4" class="pointer-events-none" />
        <rect x="730" y="286" width="22" height="32" rx="4" />
        <line x1="726" y1="296" x2="756" y2="296" stroke="currentColor" stroke-width="1.4" class="pointer-events-none" />
        <line x1="726" y1="308" x2="756" y2="308" stroke="currentColor" stroke-width="1.4" class="pointer-events-none" />
      </g>

      <!-- Actin Filaments (Cross-linked Cortical Actin Mesh) -->
      <g {style_attrs("cell-organelle-actin", "Actin filaments", is_stroke_only=True)}>
        <path d="M 262,188 Q 312,150 378,136" fill="none" stroke-width="2.4" />
        <path d="M 256,204 Q 316,162 390,148" fill="none" stroke-width="1.6" stroke-dasharray="5,3" />
        <path d="M 284,458 Q 376,506 488,504" fill="none" stroke-width="2.4" />
        <path d="M 304,446 Q 388,492 496,490" fill="none" stroke-width="1.6" stroke-dasharray="5,3" />
        <path d="M 604,116 Q 664,136 704,196" fill="none" stroke-width="2.0" />
      </g>

      <!-- Microtubules (Curved Radial Transport Tracks from Centrosome) -->
      <g {style_attrs("cell-organelle-microtubules", "Microtubules", is_stroke_only=True)}>
        <path d="M 544,208 Q 598,154 662,134" fill="none" stroke-width="2.2" />
        <path d="M 544,208 Q 624,202 710,234" fill="none" stroke-width="2.2" />
        <path d="M 544,208 Q 624,264 704,316" fill="none" stroke-width="2.0" />
        <path d="M 544,208 Q 596,330 644,448" fill="none" stroke-width="2.0" />
        <path d="M 544,208 Q 492,150 442,108" fill="none" stroke-width="1.8" />
      </g>

      <!-- Rough Endoplasmic Reticulum (Nested Perinuclear Cisternal Sheets + Ribosome Beads) -->
      <g {style_attrs("cell-organelle-er", "Endoplasmic reticulum")}>
        <path d="M 306,216 C 276,250 272,324 298,370 C 322,412 372,424 420,418 C 430,416 430,402 418,402 C 374,406 332,396 312,360 C 290,320 294,258 320,228 C 328,218 314,208 306,216 Z" />
        <path d="M 284,234 C 254,274 252,344 282,390 C 310,432 362,444 412,438 C 422,436 420,424 408,424 C 364,428 320,418 296,380 C 270,340 272,278 298,244 C 304,236 290,226 284,234 Z" />
        <path d="M 326,204 C 304,226 296,266 300,308 C 304,318 318,316 316,304 C 314,268 320,234 338,216 C 344,210 332,198 326,204 Z" />
        {ribosomes_svg}
      </g>

      <!-- Nuclear Membrane (Double Lipid Envelope + 12 Nuclear Pore Rosettes) -->
      <g {style_attrs("cell-organelle-nuclear-membrane", "Nuclear membrane")}>
        <ellipse cx="420" cy="300" rx="112" ry="96" />
        <ellipse cx="420" cy="300" rx="103" ry="87" fill="none" stroke="currentColor" stroke-width="1.2" stroke-dasharray="5,3" class="pointer-events-none" />
        {pores_svg}
      </g>

      <!-- Nucleoplasm (Shaded Nuclear Matrix + Coiled Chromatin Ribbons) -->
      <g {style_attrs("cell-organelle-nucleoplasm", "Nucleoplasm")}>
        <ellipse cx="420" cy="300" rx="99" ry="83" />
        <path d="M 346,276 C 368,244 412,240 436,264 C 460,288 492,262 502,292 C 510,318 476,348 444,334 C 412,320 384,358 352,334"
              fill="none" stroke="currentColor" stroke-opacity="0.34" stroke-width="1.7" class="pointer-events-none" />
        <path d="M 358,318 C 382,294 422,310 450,286 C 474,264 494,284 486,316"
              fill="none" stroke="currentColor" stroke-opacity="0.26" stroke-width="1.3" stroke-dasharray="3,2" class="pointer-events-none" />
      </g>

      <!-- Nucleoli (Layered Fibrillar Center + Granular Rim) -->
      <g {style_attrs("cell-organelle-nucleoli", "Nucleoli")}>
        <circle cx="390" cy="284" r="27" />
        <circle cx="386" cy="280" r="14" fill="currentColor" fill-opacity="0.22" stroke="currentColor" stroke-width="1.1" class="pointer-events-none" />
        <circle cx="380" cy="274" r="4.5" fill="#FFFFFF" fill-opacity="0.38" stroke="none" class="pointer-events-none" />
      </g>

      <!-- Nuclear Speckles (Multi-lobed Splicing Domains) -->
      <g {style_attrs("cell-organelle-speckles", "Nuclear speckles")}>
        <path d="M 446,256 C 454,248 466,252 465,262 C 464,271 452,274 445,268 C 440,264 441,259 446,256 Z" />
        <path d="M 468,282 C 476,276 486,282 484,291 C 482,299 470,300 466,293 C 463,288 464,284 468,282 Z" />
        <path d="M 444,316 C 453,310 464,315 462,325 C 460,333 448,335 442,328 C 438,323 439,318 444,316 Z" />
      </g>

      <!-- Nuclear Bodies (Double-Ringed PML & Cajal Bodies) -->
      <g {style_attrs("cell-organelle-nuclear-bodies", "Nuclear bodies")}>
        <circle cx="372" cy="336" r="8.5" />
        <circle cx="372" cy="336" r="4.0" fill="none" stroke="currentColor" stroke-width="1.0" class="pointer-events-none" />
        <circle cx="412" cy="348" r="7.5" />
        <circle cx="412" cy="348" r="3.4" fill="none" stroke="currentColor" stroke-width="1.0" class="pointer-events-none" />
      </g>

      <!-- Centrosome (Orthogonal Striated Centriole Barrels + Pericentriolar Halo) -->
      <g {style_attrs("cell-organelle-centrosome", "Centrosome")}>
        <circle cx="546" cy="206" r="22" fill-opacity="0.16" stroke-dasharray="3,2.5" />
        <g transform="translate(542,200) rotate(24)">
          <rect x="-12" y="-6" width="24" height="12" rx="3" />
          <line x1="-8" y1="-3" x2="8" y2="-3" stroke="currentColor" stroke-width="1" class="pointer-events-none" />
          <line x1="-8" y1="0" x2="8" y2="0" stroke="currentColor" stroke-width="1" class="pointer-events-none" />
          <line x1="-8" y1="3" x2="8" y2="3" stroke="currentColor" stroke-width="1" class="pointer-events-none" />
        </g>
        <g transform="translate(551,212) rotate(-66)">
          <rect x="-12" y="-6" width="24" height="12" rx="3" />
          <line x1="-8" y1="-3" x2="8" y2="-3" stroke="currentColor" stroke-width="1" class="pointer-events-none" />
          <line x1="-8" y1="0" x2="8" y2="0" stroke="currentColor" stroke-width="1" class="pointer-events-none" />
          <line x1="-8" y1="3" x2="8" y2="3" stroke="currentColor" stroke-width="1" class="pointer-events-none" />
        </g>
      </g>

      <!-- Golgi Apparatus (5 Stacked Cis-to-Trans Fenestrated Cisternae + Budding Droplets) -->
      <g {style_attrs("cell-organelle-golgi", "Golgi apparatus")}>
        <path d="M 556,282 C 584,268 622,268 646,284 C 652,288 648,296 640,293 C 618,282 586,282 562,292 C 554,295 550,286 556,282 Z" />
        <path d="M 548,298 C 582,282 628,282 656,300 C 662,304 658,313 649,309 C 624,296 584,296 554,308 C 546,311 542,302 548,298 Z" />
        <path d="M 552,315 C 584,300 626,300 652,317 C 658,321 654,329 646,326 C 622,314 586,314 558,325 C 550,328 546,319 552,315 Z" />
        <path d="M 560,332 C 586,320 622,320 644,334 C 650,338 646,345 638,342 C 618,332 588,332 566,341 C 558,344 554,335 560,332 Z" />
        <path d="M 572,348 C 592,339 616,339 634,349 C 639,352 635,359 628,356 C 612,349 594,349 577,356 C 570,359 567,351 572,348 Z" />
        <circle cx="662" cy="306" r="4.2" class="pointer-events-none" />
        <circle cx="656" cy="326" r="3.6" class="pointer-events-none" />
        <circle cx="646" cy="346" r="3.8" class="pointer-events-none" />
      </g>

      <!-- Mitochondria (3 Oriented Double-Membrane Organelles with Serpentine Cristae Folds) -->
      <g {style_attrs("cell-organelle-mitochondria", "Mitochondria")}>
        <g transform="translate(628,190) rotate(-22)">
          <rect x="-40" y="-19" width="80" height="38" rx="19" />
          <path d="M -31,0 C -26,-11 -20,-11 -17,0 C -14,11 -8,11 -5,0 C -2,-11 4,-11 7,0 C 10,11 16,11 19,0 C 22,-11 28,-11 31,0"
                fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" class="pointer-events-none" />
          <circle cx="-11" cy="-5" r="1.5" fill="currentColor" class="pointer-events-none" />
          <circle cx="13" cy="5" r="1.5" fill="currentColor" class="pointer-events-none" />
        </g>
        <g transform="translate(592,426) rotate(18)">
          <rect x="-42" y="-19" width="84" height="38" rx="19" />
          <path d="M -33,0 C -28,-11 -22,-11 -19,0 C -16,11 -10,11 -7,0 C -4,-11 2,-11 5,0 C 8,11 14,11 17,0 C 20,-11 26,-11 29,0 C 31,7 34,7 35,0"
                fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" class="pointer-events-none" />
          <circle cx="-13" cy="5" r="1.5" fill="currentColor" class="pointer-events-none" />
          <circle cx="11" cy="-5" r="1.5" fill="currentColor" class="pointer-events-none" />
        </g>
        <g transform="translate(486,456) rotate(-10)">
          <rect x="-34" y="-15" width="68" height="30" rx="15" />
          <path d="M -25,0 C -21,-9 -16,-9 -13,0 C -10,9 -5,9 -2,0 C 1,-9 6,-9 9,0 C 12,9 17,9 20,0 C 22,-7 25,-7 26,0"
                fill="none" stroke="currentColor" stroke-width="1.5" stroke-linecap="round" class="pointer-events-none" />
        </g>
      </g>

      <!-- Vesicles (Clathrin-Coated Double-Ringed Secretory Vesicles) -->
      <g {style_attrs("cell-organelle-vesicles", "Vesicles")}>
        <circle cx="688" cy="322" r="12" />
        <circle cx="688" cy="322" r="7.2" fill="none" stroke="currentColor" stroke-width="1.1" stroke-dasharray="2.5,2" class="pointer-events-none" />
        <circle cx="684" cy="318" r="2.2" fill="#FFFFFF" fill-opacity="0.45" stroke="none" class="pointer-events-none" />
        <circle cx="710" cy="292" r="9.5" />
        <circle cx="710" cy="292" r="5.2" fill="none" stroke="currentColor" stroke-width="1.0" class="pointer-events-none" />
        <circle cx="696" cy="358" r="10.5" />
        <circle cx="696" cy="358" r="6.0" fill="none" stroke="currentColor" stroke-width="1.0" stroke-dasharray="2,2" class="pointer-events-none" />
      </g>

      <!-- Lysosomes (Double-Walled Acidic Organelles with Enzyme Granules) -->
      <g {style_attrs("cell-organelle-lysosomes", "Lysosomes")}>
        <circle cx="304" cy="434" r="15" />
        <circle cx="304" cy="434" r="11" fill="none" stroke="currentColor" stroke-opacity="0.55" stroke-width="1.0" class="pointer-events-none" />
        <circle cx="299" cy="430" r="2.1" fill="currentColor" fill-opacity="0.65" class="pointer-events-none" />
        <circle cx="309" cy="436" r="1.8" fill="currentColor" fill-opacity="0.65" class="pointer-events-none" />
        <circle cx="302" cy="440" r="1.6" fill="currentColor" fill-opacity="0.65" class="pointer-events-none" />
        <circle cx="348" cy="462" r="12" />
        <circle cx="345" cy="459" r="1.8" fill="currentColor" fill-opacity="0.65" class="pointer-events-none" />
        <circle cx="352" cy="465" r="1.6" fill="currentColor" fill-opacity="0.65" class="pointer-events-none" />
      </g>

      <!-- Peroxisomes (Membrane Spheres with Crystalline Urate Oxidase Core) -->
      <g {style_attrs("cell-organelle-peroxisomes", "Peroxisomes")}>
        <circle cx="355" cy="142" r="13.5" />
        <polygon points="355,134 363,142 355,150 347,142" fill="currentColor" fill-opacity="0.30" stroke="currentColor" stroke-width="1.1" class="pointer-events-none" />
        <circle cx="462" cy="132" r="11.5" />
        <polygon points="462,126 468,132 462,138 456,132" fill="currentColor" fill-opacity="0.30" stroke="currentColor" stroke-width="1.0" class="pointer-events-none" />
      </g>

      <!-- Non-Overlapping Margin Callout Pills & Leader Lines -->
      <g id="subcell-callouts-layer">
        {callouts_svg}
      </g>
    </g>
  </svg>
</div>"""
    return svg


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="visualize_subcellular.py",
        description="Enrich HPA subcellular localization JSON and render interactive SVG cell schematic.",
    )
    parser.add_argument("--input_json", "-i", type=str, required=True, help="Path to subcellular or atlas entry JSON.")
    parser.add_argument("--output_html", type=str, required=True, help="Output path for generated HTML/SVG snippet.")
    parser.add_argument("--output_json", type=str, required=True, help="Output path for enriched subcellular JSON.")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
        in_path = Path(args.input_json)
        if not in_path.exists():
            raise FileNotFoundError(f"Input JSON file not found: {in_path}")

        raw_data = json.loads(in_path.read_text(encoding="utf-8-sig"))
        ontology = load_subcellular_ontology()
        enriched = enrich_subcellular_data(raw_data, ontology=ontology)
        svg_html = render_subcellular_svg(enriched, ontology=ontology)

        out_json_path = Path(args.output_json)
        out_json_path.parent.mkdir(parents=True, exist_ok=True)
        out_json_path.write_text(json.dumps(enriched, indent=2, allow_nan=False) + "\n", encoding="utf-8")

        out_html_path = Path(args.output_html)
        out_html_path.parent.mkdir(parents=True, exist_ok=True)
        out_html_path.write_text(svg_html + "\n", encoding="utf-8")

        logger.info("Saved enriched subcellular JSON to %s and SVG to %s", out_json_path, out_html_path)
        return 0
    except Exception as exc:
        logger.error("Subcellular visualization failed: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
