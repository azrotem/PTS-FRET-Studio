from io import BytesIO
import sys
import unittest
from pathlib import Path

from openpyxl import Workbook, load_workbook

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from app import app, read_construct_excel
from design import (
    SCAFFOLDS,
    apply_scaffold,
    calculate_sequence_metrics,
    generate_mutant_series,
    validate_sequence,
)


def make_excel_file(rows):
    workbook = Workbook()
    worksheet = workbook.active
    worksheet.append(["construct_name", "pts_sequence"])
    for row in rows:
        worksheet.append(row)
    stream = BytesIO()
    workbook.save(stream)
    stream.seek(0)
    return stream


class TestDesign(unittest.TestCase):
    def test_validate_sequence_normalizes_whitespace_and_case(self):
        self.assertEqual(
            validate_sequence(" acd efghiklmnpqrSTVWY "),
            "ACDEFGHIKLMNPQRSTVWY",
        )

    def test_validate_sequence_rejects_invalid_characters(self):
        with self.assertRaisesRegex(ValueError, "Invalid amino acid"):
            validate_sequence("PTSX")

    def test_sequence_metrics_and_mutants(self):
        metrics = calculate_sequence_metrics("PTSPTSPTS")
        self.assertEqual(metrics["length"], 9)
        self.assertEqual(metrics["P_count"], 3)
        self.assertEqual(metrics["T_count"], 3)
        self.assertEqual(metrics["S_count"], 3)
        self.assertGreater(metrics["molecular_weight_kda"], 0)
        self.assertGreaterEqual(metrics["epsilon280"], 0)

        mutants = generate_mutant_series(
            "PTSPT",
            substitutions=[("P", "A")],
            fractions=[0.6],
        )
        self.assertEqual(mutants[0]["sequence"], "PTSPT")
        self.assertEqual(mutants[1]["sequence"], "ATSAT")
        self.assertEqual(mutants[2]["sequence"], "PTS")

    def test_composition_cysteine_state_and_motif_counts(self):
        reduced = calculate_sequence_metrics(
            "CCWYSTST",
            motifs=["ST", "TST"],
            cysteine_state="reduced",
        )
        oxidized = calculate_sequence_metrics(
            "CCWYSTST",
            motifs=["ST", "TST"],
            cysteine_state="oxidized",
        )
        self.assertEqual(reduced["S_T_ratio"], "1:1")
        self.assertEqual(reduced["cysteine_count"], 2)
        self.assertEqual(reduced["motif_counts"], {"ST": 2, "TST": 1})
        self.assertEqual(reduced["epsilon280"], 5500 + 1490)
        self.assertEqual(oxidized["epsilon280"], reduced["epsilon280"] + 125)

    def test_zero_threonine_ratio_and_invalid_cysteine_state(self):
        metrics = calculate_sequence_metrics("SSCC")
        self.assertEqual(metrics["S_T_ratio"], "N/A")
        with self.assertRaisesRegex(ValueError, "Cysteine state"):
            calculate_sequence_metrics("CC", cysteine_state="unknown")

    def test_apply_scaffold_replaces_pts_placeholder(self):
        pts_sequence = "PTSPTS"
        for scaffold_name in ("hek", "bac"):
            result = apply_scaffold(pts_sequence, scaffold_name)
            self.assertNotIn("[PTS]", result)
            self.assertIn(pts_sequence, result)
            self.assertTrue(result.startswith(SCAFFOLDS[scaffold_name].split("[PTS]")[0].replace("-", "")))
            self.assertEqual(calculate_sequence_metrics(result)["sequence"], result)
        self.assertEqual(apply_scaffold(pts_sequence, "none"), pts_sequence)

    def test_excel_constructs_are_read_and_validated(self):
        workbook = make_excel_file([
            ["construct A", "pts pts"],
            ["construct B", "STP"],
        ])
        constructs = read_construct_excel(workbook)
        self.assertEqual(
            constructs,
            [
                {"name": "construct A", "sequence": "PTSPTS"},
                {"name": "construct B", "sequence": "STP"},
            ],
        )

        invalid_workbook = make_excel_file([["bad construct", "PTS-X"]])
        with self.assertRaisesRegex(ValueError, "Excel row 2"):
            read_construct_excel(invalid_workbook)

    def test_excel_upload_applies_selected_scaffold_to_all_rows(self):
        workbook = make_excel_file([
            ["construct A", "PTS"],
            ["construct B", "STP"],
        ])
        client = app.test_client()
        response = client.post(
            "/design/calculate",
            data={
                "scaffold": "bac",
                "excel_file": (workbook, "constructs.xlsx"),
            },
            content_type="multipart/form-data",
        )
        self.assertEqual(response.status_code, 200)
        page = response.get_data(as_text=True)
        self.assertIn("construct A", page)
        self.assertIn("construct B", page)
        self.assertIn("KIEEGKLVIWINGDKGYN", page)
        self.assertIn("GPCGGPTSLPQT", page)
        self.assertIn("GPCGGSTPLPQT", page)

    def test_manual_mutants_receive_selected_scaffold(self):
        response = app.test_client().post(
            "/design/calculate",
            data={
                "sequence": "PTSPTS",
                "construct_name": "manual construct",
                "scaffold": "hek",
                "mutant_from": "P",
                "mutant_to": "A",
            },
        )
        page = response.get_data(as_text=True)
        self.assertEqual(response.status_code, 200)
        self.assertIn("PKIEEGKLVIWINGDKGYN", page)
        self.assertIn("GPCGGATSATSLPQT", page)

    def test_design_route_displays_motifs_ratio_and_cysteine_metrics(self):
        response = app.test_client().post(
            "/design/calculate",
            data={
                "sequence": "CCWYSTST",
                "construct_name": "metric construct",
                "scaffold": "none",
                "motifs": "ST, TST",
                "cysteine_state": "oxidized",
                "fraction": "",
            },
        )
        page = response.get_data(as_text=True)
        self.assertEqual(response.status_code, 200)
        self.assertIn("S:T ratio", page)
        self.assertIn("1:1", page)
        self.assertIn("Cysteine (C) count", page)
        self.assertIn("ST: 2; TST: 1", page)
        self.assertIn("7115", page)

    def test_download_excel_template_contains_expected_headers_and_examples(self):
        response = app.test_client().get("/design/download-template")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(
            response.mimetype,
            "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )
        workbook = load_workbook(BytesIO(response.data), read_only=True, data_only=True)
        rows = list(workbook.active.iter_rows(values_only=True))
        workbook.close()
        self.assertEqual(rows[0], ("name", "sequence"))
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(row[0] and row[1] for row in rows[1:]))

    def test_send_to_labeling_passes_rounded_molecular_weight_and_epsilon(self):
        client = app.test_client()
        response = client.post(
            "/design/send",
            data={
                "final_sequence": "CCWYSTST",
                "construct_name": "handoff construct",
                "molecular_weight_da": "50277.640680000055",
                "epsilon280": "7115",
            },
        )
        self.assertEqual(response.status_code, 302)
        with client.session_transaction() as session:
            handoff = session["labeling_handoff"]
        self.assertEqual(handoff["name"], "handoff construct")
        self.assertEqual(handoff["molecular_weight_da"], 50277.64)
        self.assertEqual(handoff["epsilon280"], 7115)


if __name__ == "__main__":
    unittest.main()
