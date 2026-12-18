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

"""Unit, smoke, and end-to-end system tests for human-protein-atlas-database-visualize."""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

PROJECT_ROOT = Path(__file__).resolve().parent.parent
NESTED_SKILL_DIR = PROJECT_ROOT / "skills" / "human_protein_atlas_database_visualize"
SCRIPTS_DIR = PROJECT_ROOT / "scripts"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import generate_dashboard as gd  # noqa: E402
import hpa_cli  # noqa: E402
import run_pipeline as rp  # noqa: E402
import visualize_concordance as vc  # noqa: E402
import visualize_subcellular as vs  # noqa: E402
import visualize_tissue_ihc as vt  # noqa: E402


class TestSkillComplianceAndSmoke(unittest.TestCase):
    """Smoke tests for repository layout, license headers, and pre-flight license guards."""

    def test_required_directory_and_file_structure(self) -> None:
        """Verify both root and skills/human_protein_atlas_database_visualize/ layouts exist."""
        required_root_files = [
            PROJECT_ROOT / "SKILL.md",
            PROJECT_ROOT / "README.md",
            PROJECT_ROOT / "LICENSE",
            PROJECT_ROOT / "SKILL_LICENSES.md",
            PROJECT_ROOT / "requirements.txt",
            PROJECT_ROOT / "prd.md",
            PROJECT_ROOT / "documents" / "prd.md",
            PROJECT_ROOT / "assets" / "dashboard_schema.json",
            PROJECT_ROOT / "assets" / "skill_workflow_overview.png",
            PROJECT_ROOT / "references" / "citation.bib",
            PROJECT_ROOT / "references" / "dashboard_schema.md",
            PROJECT_ROOT / "references" / "search-api.md",
            PROJECT_ROOT / "references" / "subcellular_ontology.json",
            PROJECT_ROOT / "references" / "tissue_organ_mapping.json",
            PROJECT_ROOT / "sample_data" / "tp53_entry.json",
            PROJECT_ROOT / "sample_data" / "tp53_subcellular.json",
            PROJECT_ROOT / "sample_data" / "tp53_tissue_ihc.json",
            PROJECT_ROOT / "sample_data" / "erbb2_entry.json",
            PROJECT_ROOT / "sample_data" / "erbb2_subcellular.json",
            PROJECT_ROOT / "sample_data" / "erbb2_tissue_ihc.json",
        ]
        for path in required_root_files:
            self.assertTrue(path.exists(), f"Missing required root file: {path}")

        for rel in [
            "SKILL.md",
            "LICENSE",
            "references/tissue_organ_mapping.json",
            "references/subcellular_ontology.json",
            "scripts/hpa_cli.py",
            "scripts/run_pipeline.py",
            "scripts/generate_dashboard.py",
        ]:
            nested_path = NESTED_SKILL_DIR / rel
            self.assertTrue(nested_path.exists(), f"Missing required nested skill file: {nested_path}")

    def test_apache_headers_in_all_scripts(self) -> None:
        """Ensure every Python file in scripts/ begins with the Apache 2.0 license header."""
        for script_dir in [PROJECT_ROOT / "scripts", NESTED_SKILL_DIR / "scripts"]:
            for py_file in script_dir.glob("*.py"):
                content = py_file.read_text(encoding="utf-8")
                self.assertIn(
                    "Licensed under the Apache License, Version 2.0",
                    content[:250],
                    f"Missing Apache 2.0 header in {py_file}",
                )

    def test_skill_licenses_registration(self) -> None:
        """Verify SKILL_LICENSES.md registers human-protein-atlas-database-visualize."""
        content = (PROJECT_ROOT / "SKILL_LICENSES.md").read_text(encoding="utf-8")
        self.assertIn(
            "human-protein-atlas-database-visualize | https://www.proteinatlas.org/about/licence",
            content,
        )

    def test_license_guard_creation_and_timestamp(self) -> None:
        """Verify pre-flight license guard creates .licenses/human_protein_atlas_database_visualize_LICENSE.txt."""
        license_file = hpa_cli.verify_license_guard()
        self.assertTrue(license_file.exists())
        text = license_file.read_text(encoding="utf-8")
        self.assertIn("https://www.proteinatlas.org/about/licence", text)
        self.assertIn("CC BY-SA 4.0", text)
        self.assertRegex(text, r"Timestamp: \d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z")


class TestAnalyticalAndClientUnits(unittest.TestCase):
    """Unit tests for hpa_cli, visualize_subcellular, visualize_tissue_ihc, and visualize_concordance."""

    def test_hpa_cli_mock_subcommands(self) -> None:
        """Test all 5 subcommands in hpa_cli using deterministic --mock mode."""
        res_tp53 = hpa_cli.resolve_ensembl_id("TP53", mock=True)
        self.assertEqual(res_tp53["ensembl_id"], "ENSG00000141510")

        res_erbb2 = hpa_cli.resolve_ensembl_id("ERBB2", mock=True)
        self.assertEqual(res_erbb2["ensembl_id"], "ENSG00000141736")

        ihc_all = hpa_cli.get_tissue_expression("ENSG00000141510", mock=True)
        self.assertEqual(len(ihc_all["tissues"]), 44)

        ihc_filtered = hpa_cli.get_tissue_expression(
            "ENSG00000141510",
            tissues=["cerebral cortex", "liver"],
            mock=True,
        )
        self.assertEqual(len(ihc_filtered["tissues"]), 2)

        subcell = hpa_cli.get_subcellular_location("ENSG00000141510", mock=True)
        self.assertIn("Nucleoplasm", subcell["main_locations"])
        self.assertIn("Cytosol", subcell["additional_locations"])

        entry = hpa_cli.get_atlas_entry("ENSG00000141510", mock=True)
        self.assertEqual(entry["Gene"], "TP53")
        self.assertEqual(entry["Uniprot"], "P04637")

        search_res = hpa_cli.search_hpa("tissue_category_rna:Brain;Tissue enriched", mock=True)
        self.assertGreaterEqual(len(search_res), 1)

    def test_error_handling_edge_cases(self) -> None:
        """Verify defensive error handling on invalid Ensembl IDs and unrecognized symbols."""
        with self.assertRaises(ValueError):
            hpa_cli.resolve_ensembl_id("", mock=True)
        with self.assertRaises(ValueError):
            hpa_cli.resolve_ensembl_id("NONEXISTENT_GENE_XYZ", mock=True)
        with self.assertRaises(ValueError):
            hpa_cli.get_tissue_expression("INVALID_ID_123", mock=True)

    def test_subcellular_enrichment_and_svg(self) -> None:
        """Verify GO term enrichment and SVG active organelle highlighting."""
        subcell_raw = hpa_cli.get_subcellular_location("ENSG00000141510", mock=True)
        enriched = vs.enrich_subcellular_data(subcell_raw)
        self.assertIn("cell-organelle-nucleoplasm", enriched["active_organelle_ids"])
        self.assertIn("cell-organelle-cytosol", enriched["active_organelle_ids"])

        svg = vs.render_subcellular_svg(enriched)
        self.assertIn('id="cell-organelle-nucleoplasm"', svg)
        self.assertIn("GO:0005654", svg)
        self.assertIn("organelle-active-main", svg)

    def test_tissue_ihc_scoring_and_10_systems(self) -> None:
        """Verify 44 tissues group into 10 anatomical systems with accurate staining scores."""
        ihc_raw = hpa_cli.get_tissue_expression("ENSG00000141510", mock=True)
        summary = vt.analyze_tissue_ihc(ihc_raw)
        self.assertEqual(summary["total_tissues_profiled"], 44)
        self.assertEqual(summary["high_expression_count"], 12)
        self.assertEqual(summary["medium_expression_count"], 18)
        self.assertEqual(summary["low_expression_count"], 8)
        self.assertEqual(summary["not_detected_count"], 6)
        self.assertEqual(len(summary["organ_systems"]), 10)

        for sys_name, score in summary["organ_system_scores"].items():
            self.assertGreaterEqual(score, 0.0, f"Negative score for {sys_name}")
            self.assertLessEqual(score, 3.0, f"Score > 3.0 for {sys_name}")

    def test_concordance_quadrant_evaluation(self) -> None:
        """Verify RNA nTPM vs. IHC staining 2x2 concordance calculation."""
        entry = hpa_cli.get_atlas_entry("ENSG00000141510", mock=True)
        ihc = hpa_cli.get_tissue_expression("ENSG00000141510", mock=True)
        conc = vc.evaluate_concordance(entry, ihc)
        self.assertEqual(conc["concordance_score"], 0.82)
        self.assertEqual(conc["concordance_classification"], "High Concordance")
        self.assertEqual(conc["total_evaluated_tissues"], 44)

    def test_argparse_flags_before_and_after_subcommand(self) -> None:
        """Flags --mock and --output before a subcommand must not be overwritten by subparser defaults."""
        parser = hpa_cli.build_parser()
        args_before = parser.parse_args(["--mock", "-o", "out.json", "resolve-ensembl-id", "TP53"])
        self.assertTrue(args_before.mock)
        self.assertEqual(args_before.output, "out.json")

        args_after = parser.parse_args(["resolve-ensembl-id", "TP53", "--mock", "--output", "out2.json"])
        self.assertTrue(args_after.mock)
        self.assertEqual(args_after.output, "out2.json")

    def test_mock_gene_mapping_and_pipeline_reconciliation_fail_closed(self) -> None:
        """Mock mode must fail closed on unsupported genes; run_pipeline must validate and reconcile --ensembl_id."""
        with self.assertRaises(ValueError):
            hpa_cli.resolve_ensembl_id("BRCA1", mock=True)
        with self.assertRaises(ValueError):
            hpa_cli.get_atlas_entry("ENSG00000012048", mock=True)
        with self.assertRaises(ValueError):
            hpa_cli.get_tissue_expression("ENSG00000012048", mock=True)

        with tempfile.TemporaryDirectory() as tmpdir:
            with self.assertRaises(ValueError):
                rp.run_pipeline(gene="TP53", ensembl_id="TOTALLY_INVALID", output_dir=tmpdir, mock=True)
            with self.assertRaises(ValueError):
                rp.run_pipeline(gene="TP53", ensembl_id="ENSG00000141736", output_dir=tmpdir, mock=True)
            with self.assertRaises(ValueError):
                rp.run_pipeline(gene="", ensembl_id="ENSG00000141510", output_dir=tmpdir, mock=True)
            with self.assertRaises(ValueError):
                rp.run_pipeline(gene="TP53", output_dir="   ", mock=True)

            nonexistent_out = Path(tmpdir) / "should_not_be_created"
            with self.assertRaises(ValueError):
                rp.run_pipeline(gene="TP53", ensembl_id="ENSG00000141736", output_dir=str(nonexistent_out), mock=True)
            self.assertFalse(nonexistent_out.exists(), "Failed validation must not create output directory")

    def test_concordance_no_fabrication_and_live_payload_no_tp53_fallback(self) -> None:
        """Missing RNA must not fabricate 1.00 concordance; live entries must not receive TP53 fallbacks."""
        ihc = hpa_cli.get_tissue_expression("ENSG00000141510", mock=True)
        empty_rna_entry = {
            "Gene": "BRCA1",
            "Ensembl": "ENSG00000012048",
            "RNA tissue specific nTPM": {"liver": "NaN", "colon": float("inf")},
            "RNA_protein_agreement": None,
        }
        conc = vc.evaluate_concordance(empty_rna_entry, ihc)
        self.assertEqual(conc["total_evaluated_tissues"], 0)
        self.assertEqual(conc["concordance_score"], 0.0)
        self.assertIn("Insufficient", conc["concordance_classification"])

        sub_raw = {"ensembl_id": "ENSG00000012048", "gene_symbol": "BRCA1", "main_locations": ["Nucleoplasm"]}
        payload = gd.build_dashboard_payload("BRCA1", empty_rna_entry, sub_raw, ihc, concordance_data=conc)
        self.assertEqual(payload["ensembl_id"], "ENSG00000012048")
        self.assertEqual(payload["uniprot_id"], "N/A")
        self.assertEqual(payload["pathology_summary"]["cancer_types"], [])
        self.assertEqual(payload["pathology_summary"]["prognostic_status"], "Not available")

    def test_xml_tissue_parsing_and_live_json_record_selection(self) -> None:
        """XML parser must restrict to IHC tissue blocks; live JSON must match exact Ensembl ID without hardcoding Approved."""
        xml_sample = (
            '<?xml version="1.0"?>'
            "<proteinAtlas><entry>"
            "<name>BRCA1</name>"
            '<tissueExpression technology="IHC" assayType="tissue">'
            "<verification>Supported</verification>"
            '<data><tissue>liver</tissue><tissueCell><cellType>hepatocytes</cellType></tissueCell>'
            '<level type="expression">Low</level></data>'
            "</tissueExpression>"
            '<tissueExpression technology="RNA" assayType="pathology">'
            "<verification>Uncertain</verification>"
            '<data><tissue>liver</tissue><level type="expression">High</level></data>'
            "</tissueExpression>"
            "</entry></proteinAtlas>"
        )
        parsed = hpa_cli._parse_xml_tissue_expression(xml_sample, "ENSG00000012048")
        self.assertEqual(parsed["gene_symbol"], "BRCA1")
        self.assertEqual(parsed["verification"], "Supported")
        self.assertEqual(len(parsed["tissues"]), 1)
        self.assertEqual(parsed["tissues"][0]["level"], "Low")

        fake_client = mock.MagicMock()
        fake_client.get_text.return_value = json.dumps([
            "not-a-dict",
            {"Gene": "OTHER", "Ensembl": "ENSG00000999999", "Subcellular main location": "Cytosol"},
            {"Gene": "BRCA1", "Ensembl": "ENSG00000012048", "Subcellular main location": "Nucleoplasm;Nucleoli"},
        ])
        sub = hpa_cli.get_subcellular_location("ENSG00000012048", mock=False, client=fake_client)
        self.assertEqual(sub["gene_symbol"], "BRCA1")
        self.assertEqual(sub["reliability"], "Uncertain")
        self.assertEqual(sub["main_locations"], ["Nucleoplasm", "Nucleoli"])

        entry = hpa_cli.get_atlas_entry("ENSG00000012048", mock=False, client=fake_client)
        self.assertEqual(entry["Gene"], "BRCA1")
        self.assertEqual(entry["RNA_protein_agreement"]["reliability"], "Uncertain")

        fake_client.get_text.return_value = json.dumps([{"Gene": "BRCA1", "Ensembl": ""}])
        with self.assertRaises(ValueError):
            hpa_cli.resolve_ensembl_id("BRCA1", mock=False, client=fake_client)

    def test_tissues_filter_validation_and_bom_tissue_subcellular_edge_cases(self) -> None:
        """Invalid/empty/zero-match --tissues must fail closed; tissue/subcellular edge cases must be handled accurately."""
        with self.assertRaises(ValueError):
            hpa_cli._parse_tissues_arg(" , , ")
        with self.assertRaises(ValueError):
            hpa_cli.get_tissue_expression("ENSG00000141510", tissues=[], mock=True)
        with self.assertRaises(ValueError):
            hpa_cli.get_tissue_expression("ENSG00000141510", tissues=["nonexistent_tissue"], mock=True)
        self.assertEqual(
            hpa_cli.main(["get-tissue-expression", "ENSG00000141510", "--tissues", " , ", "--mock"]),
            1,
        )

        # Tissue IHC: blanks, duplicates, unmapped -> Other / Unmapped, explicit mapping={}
        summary = vt.analyze_tissue_ihc(
            {
                "ensembl_id": "ENSG00000141510",
                "gene_symbol": "TP53",
                "tissues": [
                    {"tissue": "", "level": "High"},
                    {"tissue": "liver", "level": "Low"},
                    {"tissue": "Liver", "level": "High"},
                    {"tissue": "mystery_organ", "level": "Medium"},
                ],
            },
            mapping={},
        )
        self.assertEqual(summary["total_tissues_profiled"], 2)
        self.assertEqual(summary["high_expression_count"], 1)
        self.assertEqual(summary["medium_expression_count"], 1)
        self.assertIn("Other / Unmapped", summary["organ_systems"])
        self.assertNotIn("Musculoskeletal", summary["organ_systems"])

        # UTF-8 BOM JSON and non-dict rejection
        with tempfile.TemporaryDirectory() as tmpdir:
            bom_in = Path(tmpdir) / "bom_ihc.json"
            bom_in.write_bytes(
                b"\xef\xbb\xbf" + json.dumps({"tissues": [{"tissue": "liver", "level": "High"}]}).encode("utf-8")
            )
            rc = vt.main([
                "--input_json", str(bom_in),
                "--output_json", str(Path(tmpdir) / "out.json"),
                "--output_html", str(Path(tmpdir) / "out.html"),
            ])
            self.assertEqual(rc, 0)
            with self.assertRaises(ValueError):
                vt.analyze_tissue_ihc([])  # type: ignore[arg-type]

        # Subcellular: semicolon delimiters, whitespace-padded Main, Main precedence over Additional, ontology={}, null agreement
        sub_enriched = vs.enrich_subcellular_data(
            {
                "ensembl_id": "ENSG00000141510",
                "gene_symbol": "TP53",
                "Subcellular main location": " Nucleoplasm ; Cytosol ",
                "Subcellular additional location": "Vesicles",
                "RNA_protein_agreement": None,
            },
            ontology={},
        )
        self.assertEqual(sub_enriched["main_locations"], ["Nucleoplasm", "Cytosol"])
        tiers = {a["name"]: a["localization_type"] for a in sub_enriched["annotations"]}
        self.assertEqual(tiers["Nucleoplasm"], "Main")
        self.assertEqual(tiers["Cytosol"], "Main")
        self.assertEqual(tiers["Vesicles"], "Additional")

        svg_precedence = vs.render_subcellular_svg(
            {
                "annotations": [
                    {"name": "Nucleoplasm", "localization_type": "Main", "svg_element_id": "cell-organelle-nucleoplasm"},
                    {"name": "Nuclear bodies", "localization_type": "Additional", "svg_element_id": "cell-organelle-nucleoplasm"},
                ]
            }
        )
        self.assertIn('id="cell-organelle-nucleoplasm" class="organelle-node organelle-active-main"', svg_precedence)

    def test_generate_dashboard_explicit_missing_concordance_and_validation(self) -> None:
        """Missing explicit --concordance_json must fail closed; Python payload validator must reject malformed shapes."""
        with tempfile.TemporaryDirectory() as tmpdir:
            rc = gd.main([
                "--gene_symbol", "TP53",
                "--atlas_entry", str(PROJECT_ROOT / "sample_data" / "tp53_entry.json"),
                "--subcellular_json", str(PROJECT_ROOT / "sample_data" / "tp53_subcellular.json"),
                "--tissue_json", str(PROJECT_ROOT / "sample_data" / "tp53_tissue_ihc.json"),
                "--concordance_json", str(Path(tmpdir) / "DOES_NOT_EXIST.json"),
                "--output", str(Path(tmpdir) / "out.html"),
            ])
            self.assertEqual(rc, 1)

        with self.assertRaises(ValueError):
            gd.validate_dashboard_payload({
                "gene_symbol": "TP53",
                "ensembl_id": "ENSG1",
                "uniprot_id": "P04637",
                "gene_description": "desc",
                "validation_status": "Approved",
                "rna_protein_agreement": {},
                "subcellular_summary": {},
                "tissue_ihc_summary": {},
                "concordance_summary": {},
                "pathology_summary": {},
            })

        # Explicit empty --concordance_json and invalid host_theme must fail closed
        with tempfile.TemporaryDirectory() as tmpdir:
            rc_empty = gd.main([
                "--gene_symbol", "TP53",
                "--atlas_entry", str(PROJECT_ROOT / "sample_data" / "tp53_entry.json"),
                "--subcellular_json", str(PROJECT_ROOT / "sample_data" / "tp53_subcellular.json"),
                "--tissue_json", str(PROJECT_ROOT / "sample_data" / "tp53_tissue_ihc.json"),
                "--concordance_json", "",
                "--output", str(Path(tmpdir) / "out.html"),
            ])
            self.assertEqual(rc_empty, 1)

        entry = hpa_cli.get_atlas_entry("ENSG00000141510", mock=True)
        sub = hpa_cli.get_subcellular_location("ENSG00000141510", mock=True)
        ihc = hpa_cli.get_tissue_expression("ENSG00000141510", mock=True)
        with self.assertRaises(ValueError):
            gd.build_dashboard_payload("TP53", entry, sub, ihc, host_theme="neon")

    def test_p1_p2_boundary_parity_null_and_dedup_regressions(self) -> None:
        """Verify XML multi-cell/duplicate highest-score parsing, concordance/IHC parity, schema-minimal rendering, and null hygiene."""
        # 1. XML parser picks highest-scoring <tissueCell> and never downgrades duplicate tissues
        multi_cell_xml = (
            '<?xml version="1.0"?>'
            "<proteinAtlas><entry><name>TP53</name>"
            '<tissueExpression technology="IHC" assayType="tissue">'
            "<verification>Approved</verification>"
            "<data><tissue>liver</tissue>"
            '<tissueCell><cellType>bile duct cells</cellType><level type="expression">Not detected</level></tissueCell>'
            '<tissueCell><cellType>hepatocytes</cellType><level type="expression">High</level></tissueCell>'
            "</data>"
            "<data><tissue>liver</tissue>"
            '<tissueCell><cellType>stroma</cellType><level type="expression">Low</level></tissueCell>'
            "</data>"
            "</tissueExpression></entry></proteinAtlas>"
        )
        parsed = hpa_cli._parse_xml_tissue_expression(multi_cell_xml, "ENSG00000141510")
        self.assertEqual(len(parsed["tissues"]), 1)
        self.assertEqual(parsed["tissues"][0]["level"], "High")
        self.assertEqual(parsed["tissues"][0]["cell_type"], "hepatocytes")

        # 2. List normalizers ignore None and whitespace-only Gene falls back cleanly
        self.assertEqual(hpa_cli._normalize_list_field([None, "Nucleoplasm", "  "]), ["Nucleoplasm"])
        self.assertEqual(vs._normalize_locations([None, "Cytosol", "cytosol"]), ["Cytosol"])
        self.assertEqual(gd._split_list_field([None, "p53"]), ["p53"])

        # 3. Subcellular partial locations_all still retains main/additional locations; custom ontology missing optional keys works
        sub_partial = vs.enrich_subcellular_data({
            "ensembl_id": "ENSG00000141510",
            "gene_symbol": "TP53",
            "locations_all": ["Nucleoplasm"],
            "main_locations": ["Nucleoplasm"],
            "additional_locations": ["Cytosol"],
        })
        self.assertIn("Cytosol", sub_partial["locations_all"])
        self.assertIn("cell-organelle-cytosol", sub_partial["active_organelle_ids"])
        svg_custom = vs.render_subcellular_svg(sub_partial, ontology={"Nucleoplasm": {"svg_element_id": "cell-organelle-nucleoplasm"}})
        self.assertIn('id="cell-organelle-nucleoplasm"', svg_custom)

        # 4. Concordance deduplicates tissues by highest score (parity with analyze_tissue_ihc) and ignores None tissue
        dup_ihc = {
            "ensembl_id": "ENSG00000141510",
            "gene_symbol": "TP53",
            "tissues": [
                {"tissue": None, "level": "High"},
                {"tissue": "liver", "level": "Low"},
                {"tissue": "Liver", "level": "High"},
            ],
        }
        conc = vc.evaluate_concordance(
            {"Gene": "TP53", "Ensembl": "ENSG00000141510", "RNA tissue specific nTPM": {"liver": 25.0}},
            dup_ihc,
        )
        self.assertEqual(conc["total_evaluated_tissues"], 1)
        self.assertEqual(conc["tissue_points"][0]["protein_score"], 3)
        self.assertEqual(conc["concordance_score"], 1.0)
        with self.assertRaises(ValueError):
            vc.render_concordance_html({"concordance_score": 1.5, "quadrant_counts": {}})
        with self.assertRaises(ValueError):
            vc.render_concordance_html({"concordance_score": None, "quadrant_counts": {}})

        # 5. Schema-minimal tissue_ihc_summary (omitting ranked_organ_systems, uberon_id, cell_type) renders cleanly
        minimal_payload = {
            "gene_symbol": "TP53",
            "ensembl_id": "ENSG00000141510",
            "uniprot_id": "P04637",
            "gene_description": "tumor protein p53",
            "validation_status": "Approved",
            "rna_protein_agreement": {"reliability": "Approved", "description": "Agreement"},
            "subcellular_summary": {
                "main_locations": ["Nucleoplasm"],
                "additional_locations": [],
                "locations_all": ["Nucleoplasm"],
                "active_organelle_ids": ["cell-organelle-nucleoplasm"],
                "annotations": [None, {"name": "Nucleoplasm", "localization_type": "Main", "go_id": "GO:0005654", "svg_element_id": "cell-organelle-nucleoplasm"}],
            },
            "tissue_ihc_summary": {
                "total_tissues_profiled": 1,
                "high_expression_count": 0,
                "medium_expression_count": 1,
                "low_expression_count": 0,
                "not_detected_count": 0,
                "organ_systems": {
                    "Central Nervous System": [
                        {"tissue": "cerebral cortex", "organ": "brain", "level": "Medium", "score": 2}
                    ]
                },
            },
            "concordance_summary": {
                "concordance_score": 0.82,
                "concordance_classification": "High Concordance",
                "discordant_tissues": [],
            },
            "pathology_summary": {
                "prognostic_status": "Unfavorable",
                "cancer_types_summary": "Summary",
                "cancer_types": [{"cancer": "Breast cancer", "high_medium_fraction": None, "p_value": ""}],
            },
        }
        rendered = gd.render_dashboard_html(minimal_payload)
        self.assertIn("Central Nervous System", rendered)
        self.assertIn("cerebral cortex", rendered)
        self.assertIn("p = 1.00000", rendered)

        # 6. hpa_cli._write_output rejects NaN (allow_nan=False parity)
        with self.assertRaises(ValueError):
            hpa_cli._write_output({"bad": float("nan")}, None)


class TestEndToEndPipelineAndDashboard(unittest.TestCase):
    """End-to-end system tests validating CLI execution and dashboard.html output."""

    def test_pipeline_cli_execution_and_dashboard_verification(self) -> None:
        """Run skills/human_protein_atlas_database_visualize/scripts/run_pipeline.py end-to-end without mutating tracked dashboard.html."""
        root_dashboard = PROJECT_ROOT / "dashboard.html"
        nested_dashboard = NESTED_SKILL_DIR / "dashboard.html"
        root_before = root_dashboard.read_bytes()
        nested_before = nested_dashboard.read_bytes()

        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                sys.executable,
                str(NESTED_SKILL_DIR / "scripts" / "run_pipeline.py"),
                "--gene",
                "TP53",
                "--mock",
                "-o",
                tmpdir,
            ]
            env = dict(os.environ)
            env["GTK_THEME"] = "Adwaita:dark"
            proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", check=False, env=env)
            self.assertEqual(proc.returncode, 0, f"Pipeline failed: {proc.stderr}")

            self.assertEqual(
                root_dashboard.read_bytes(),
                root_before,
                "Running run_pipeline.py with -o must not overwrite tracked root dashboard.html",
            )
            self.assertEqual(
                nested_dashboard.read_bytes(),
                nested_before,
                "Running run_pipeline.py with -o must not overwrite tracked nested dashboard.html",
            )

            dashboard_file = Path(tmpdir) / "dashboard.html"
            self.assertTrue(dashboard_file.exists(), "dashboard.html was not generated")
            self.assertGreater(
                dashboard_file.stat().st_size,
                15 * 1024,
                "dashboard.html must be > 15 KB",
            )

            html_text = dashboard_file.read_text(encoding="utf-8")
            match = re.search(
                r'<script id="hpa-dashboard-data" type="application/json">\s*(.*?)\s*</script>',
                html_text,
                flags=re.DOTALL,
            )
            self.assertIsNotNone(match, "Missing #hpa-dashboard-data JSON island")
            island_data = json.loads(match.group(1))
            self.assertEqual(island_data["gene_symbol"], "TP53")
            self.assertEqual(island_data["ensembl_id"], "ENSG00000141510")
            self.assertEqual(island_data["tissue_ihc_summary"]["total_tissues_profiled"], 44)

            self.assertIn("10.1126/science.1260419", html_text)
            self.assertIn("10.1126/science.aal3321", html_text)
            self.assertIn("must not be used as clinical diagnostic or medical guidance", html_text)

            for btn_id, expected_mode in [
                ("theme-btn-light", "light"),
                ("theme-btn-dark", "dark"),
                ("theme-btn-system", "system"),
            ]:
                btn_match = re.search(
                    rf'<button id="{btn_id}"[^>]*data-theme-mode="{expected_mode}"[^>]*>(.*?)</button>',
                    html_text,
                    flags=re.DOTALL,
                )
                self.assertIsNotNone(btn_match, f"Missing #{btn_id} in dashboard.html")
                btn_inner = btn_match.group(1)
                self.assertIn("<svg", btn_inner)
                stripped_non_svg = re.sub(r"<svg.*?</svg>", "", btn_inner, flags=re.DOTALL).strip()
                self.assertEqual(stripped_non_svg, "", f"#{btn_id} must contain only SVG icon")

            for required_token in [
                "#FAFAF9", "#FFFFFF", "#E7E5E4", "#1C1917", "#787774",
                "#0D0E11", "#16171D", "#292A30", "#ECE8E2", "#9A9895",
                "#0D9488", "#D97706", "#4F46E5", "#059669", "#E11D48",
                "DM Sans", "Instrument Serif", "IBM Plex Mono",
                "Structural Data Diagram", "Interactive Relationship Node Map",
            ]:
                self.assertIn(required_token, html_text, f"Missing required design token: {required_token}")

            self.assertIn('id="hpa-3d-physics-viewport"', html_text)
            self.assertIn('id="hpa-relationship-node-map"', html_text)
            self.assertIn('id="concordance-scatter-viewport"', html_text)
            self.assertIn("pipeline_provenance", island_data)
            self.assertIn("system_theme", island_data)

            root_dashboard = PROJECT_ROOT / "dashboard.html"
            self.assertTrue(root_dashboard.exists(), "Project root dashboard.html must exist for local testing")
            workflow_img = PROJECT_ROOT / "assets" / "skill_workflow_overview.png"
            self.assertTrue(workflow_img.exists(), "assets/skill_workflow_overview.png must exist")
            readme_text = (PROJECT_ROOT / "README.md").read_text(encoding="utf-8")
            self.assertIn("Apache License, Version 2.0", readme_text)
            self.assertIn("LICENSE", readme_text)
            self.assertIn("assets/skill_workflow_overview.png", readme_text)


if __name__ == "__main__":
    unittest.main()
