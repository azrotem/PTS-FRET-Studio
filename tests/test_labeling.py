import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from app import app
from labeling import (
    DYE_PRESETS,
    calculate_dol,
    calculate_protein_concentration,
    plan_reaction,
)


class TestLabeling(unittest.TestCase):
    def test_protein_stock_concentration_with_and_without_molecular_weight(self):
        result = calculate_protein_concentration(0.5, 50000, 1.0, 50000)
        self.assertAlmostEqual(result["protein_concentration_um"], 10.0)
        self.assertAlmostEqual(result["concentration_mg_ml"], 0.5)

        result_without_weight = calculate_protein_concentration(0.5, 50000)
        self.assertAlmostEqual(result_without_weight["concentration_um"], 10.0)
        self.assertIsNone(result_without_weight["concentration_mg_ml"])

    def test_protein_stock_concentration_rejects_invalid_values(self):
        with self.assertRaisesRegex(ValueError, "A280"):
            calculate_protein_concentration(-0.1, 50000)
        with self.assertRaisesRegex(ValueError, "Path length"):
            calculate_protein_concentration(0.5, 50000, 0)

    def test_reaction_planner_and_hardcoded_dmso_fraction(self):
        result = plan_reaction(
            protein_stock_um=100,
            reaction_volume_ul=100,
            dye_stock_mm=10,
            target_ratio=5,
        )
        self.assertAlmostEqual(result["protein_volume_ul"], 95.238095238, places=6)
        self.assertAlmostEqual(result["dye_volume_ul"], 4.761904762, places=6)
        self.assertAlmostEqual(
            result["buffer_volume_ul"],
            100 - result["protein_volume_ul"] - result["dye_volume_ul"],
        )
        self.assertAlmostEqual(
            result["final_dye_um"] / result["final_protein_um"],
            5,
        )
        self.assertAlmostEqual(
            result["dmso_percent"],
            result["dye_volume_ul"],
        )

    def test_reaction_planner_rejects_non_positive_inputs(self):
        with self.assertRaisesRegex(ValueError, "positive"):
            plan_reaction(100, 100, 10, 0)

    def test_dye_presets_and_dol_outputs(self):
        self.assertEqual(DYE_PRESETS["Alexa Fluor 488"]["epsilon_dye"], 73000)
        self.assertEqual(DYE_PRESETS["Alexa Fluor 488"]["cf280"], 0.11)
        self.assertEqual(DYE_PRESETS["Alexa Fluor 594"]["epsilon_dye"], 92000)
        self.assertEqual(DYE_PRESETS["Alexa Fluor 594"]["cf280"], 0.56)

        result = calculate_dol(0.5, 0.2, 50000, 73000, 0.11, 1.0)
        self.assertAlmostEqual(result["protein_concentration_um"], 9.56)
        self.assertAlmostEqual(
            result["dye_concentration_um"],
            0.2 / 73000 * 1_000_000,
        )
        self.assertTrue(result["protein_dye_ratio"].startswith("1 : "))
        self.assertAlmostEqual(
            result["dol_percent"],
            result["dye_per_protein"] * 100,
        )
        self.assertIn(
            result["status"],
            {"under-labeled", "optimal", "over-labeled"},
        )

    def test_cards_submit_independently_and_preserve_other_results(self):
        client = app.test_client()
        stock_response = client.post(
            "/labeling",
            data={
                "action": "stock",
                "stock_a280": "0.5",
                "stock_protein_epsilon": "50000",
                "stock_path_length": "1.0",
                "molecular_weight_da": "50000",
            },
        )
        self.assertEqual(stock_response.status_code, 200)
        self.assertIn(b"10.00", stock_response.data)

        reaction_response = client.post(
            "/labeling",
            data={
                "action": "reaction",
                "protein_um": "100",
                "volume_ul": "100",
                "dye_mm": "10",
                "target_ratio": "5",
            },
        )
        self.assertEqual(reaction_response.status_code, 200)
        self.assertIn(b"0.500 mg/mL", reaction_response.data)
        self.assertIn(b"4.76", reaction_response.data)

    def test_preset_values_are_enforced_by_server(self):
        client = app.test_client()
        response = client.post(
            "/labeling",
            data={
                "action": "dol",
                "dye_preset": "Alexa Fluor 594",
                "a280": "0.5",
                "adye": "0.2",
                "protein_epsilon": "50000",
                "dye_epsilon": "1",
                "cf280": "0",
                "path_length": "1",
            },
        )
        self.assertEqual(response.status_code, 200)
        self.assertIn(b"A590", response.data)
        self.assertIn(b'value="92000.0"', response.data)
        self.assertIn(b'value="0.56"', response.data)


if __name__ == "__main__":
    unittest.main()
