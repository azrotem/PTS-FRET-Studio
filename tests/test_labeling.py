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
    normalize_dol_result,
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

    def test_reaction_planner_warns_when_dye_volume_below_one_microliter(self):
        result = plan_reaction(100, 100, 100, 1)
        self.assertLess(result["dye_volume_ul"], 1.0)
        self.assertTrue(result["dye_volume_warning"])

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

    def test_dol_validates_corrected_absorbance(self):
        with self.assertRaisesRegex(
            ValueError,
            "Corrected absorbance .* must be greater than zero",
        ):
            calculate_dol(0.1, 1, 50000, 73000, 0.11)

    def test_dol_optimal_range_scales_with_number_of_sites(self):
        single_site = calculate_dol(
            a280=0.5,
            adye=0.7225,
            protein_epsilon=50000,
            dye_epsilon=85000,
            cf280=0,
            number_of_sites=1,
        )
        two_sites = calculate_dol(
            a280=0.5,
            adye=0.7225,
            protein_epsilon=50000,
            dye_epsilon=85000,
            cf280=0,
            number_of_sites=2,
        )
        self.assertAlmostEqual(single_site["dol_percent"], 85)
        self.assertEqual(single_site["status"], "optimal")
        self.assertEqual(two_sites["status"], "under-labeled")
        self.assertEqual(two_sites["target_dol_percent"], 200)
        with self.assertRaisesRegex(ValueError, "1 or 2"):
            calculate_dol(0.5, 0.2, 50000, 73000, 0.11, number_of_sites=3)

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

    def test_stock_concentration_action_preserves_reaction_fields(self):
        client = app.test_client()
        client.post(
            "/labeling",
            data={
                "action": "reaction",
                "protein_um": "25",
                "volume_ul": "80",
                "dye_mm": "5",
                "target_ratio": "3",
            },
        )
        client.post(
            "/labeling",
            data={
                "action": "stock",
                "stock_a280": "0.5",
                "stock_protein_epsilon": "50000",
                "stock_path_length": "1.0",
                "molecular_weight_da": "50000",
            },
        )
        response = client.post(
            "/labeling",
            data={"action": "use_stock", "stock_concentration_um": "10"},
        )
        self.assertEqual(response.status_code, 200)
        page = response.get_data(as_text=True)
        self.assertRegex(page, r'name="protein_um"[^>]*value="10\.00"')
        self.assertRegex(page, r'name="volume_ul"[^>]*value="80"')
        self.assertRegex(page, r'name="dye_mm"[^>]*value="5"')
        self.assertRegex(page, r'name="target_ratio"[^>]*value="3"')

    def test_card_b_shows_low_dye_volume_warning(self):
        response = app.test_client().post(
            "/labeling",
            data={
                "action": "reaction",
                "protein_um": "100",
                "volume_ul": "100",
                "dye_mm": "100",
                "target_ratio": "1",
            },
        )
        self.assertEqual(response.status_code, 200)
        self.assertIn(b"Dye volume is below 1.0", response.data)
        self.assertIn(b"working dilution", response.data)

    def test_add_to_batch_and_export_multiple_samples(self):
        client = app.test_client()
        dol_inputs = {
            "action": "add_to_batch",
            "dye_preset": "Alexa Fluor 488",
            "a280": "0.5",
            "adye": "0.2",
            "protein_epsilon": "50000",
            "path_length": "1",
            "number_of_sites": "1",
        }
        first = client.post(
            "/labeling",
            data={**dol_inputs, "construct_name": "sample one"},
        )
        self.assertEqual(first.status_code, 200)
        self.assertIn(b"sample one", first.data)
        second = client.post(
            "/labeling",
            data={
                **dol_inputs,
                "construct_name": "sample two",
                "dye_preset": "Alexa Fluor 594",
                "number_of_sites": "2",
            },
        )
        self.assertIn(b"sample one", second.data)
        self.assertIn(b"sample two", second.data)

        export = client.post("/labeling/download-batch")
        self.assertEqual(export.status_code, 200)
        self.assertIn(b"sample_name,dye,number_of_sites", export.data)
        self.assertIn(b"sample one", export.data)
        self.assertIn(b"sample two", export.data)

    def test_labeling_route_handles_fresh_and_legacy_dol_sessions(self):
        client = app.test_client()
        self.assertEqual(client.get("/labeling").status_code, 200)

        card_c_data = {
            "dye_preset": "Alexa Fluor 488",
            "a280": "0.5",
            "adye": "0.2",
            "protein_epsilon": "50000",
            "path_length": "1",
            "number_of_sites": "2",
            "construct_name": "route sample",
        }
        calculated = client.post(
            "/labeling",
            data={**card_c_data, "action": "dol"},
        )
        self.assertEqual(calculated.status_code, 200)
        self.assertIn(b"Optimal target range", calculated.data)
        self.assertIn(b"100\xe2\x80\x93300%", calculated.data)

        added = client.post(
            "/labeling",
            data={**card_c_data, "action": "add_to_batch"},
        )
        self.assertEqual(added.status_code, 200)
        self.assertIn(b"route sample", added.data)

        legacy_dol = calculate_dol(0.5, 0.2, 50000, 73000, 0.11, number_of_sites=2)
        legacy_dol.pop("lower_optimal_dol_percent")
        legacy_dol.pop("upper_optimal_dol_percent")
        legacy_dol.pop("target_dol_percent")
        legacy_batch_row = {
            "sample_name": "legacy sample",
            "dye": "Alexa Fluor 488",
            "number_of_sites": 2,
            "protein_concentration_um": legacy_dol["protein_concentration_um"],
            "dye_concentration_um": legacy_dol["dye_concentration_um"],
            "protein_dye_ratio": legacy_dol["protein_dye_ratio"],
            "dol_percent": legacy_dol["dol_percent"],
            "status": legacy_dol["status"],
        }
        with client.session_transaction() as state:
            state["labeling_calculations"] = {
                "values": {"construct_name": "legacy sample"},
                "results": {"dol": legacy_dol},
                "errors": {},
            }
            state["labeling_batch"] = [legacy_batch_row]

        legacy_page = client.get("/labeling")
        self.assertEqual(legacy_page.status_code, 200)
        self.assertIn(b"legacy sample", legacy_page.data)
        self.assertIn(b"100\xe2\x80\x93300%", legacy_page.data)

        normalized = normalize_dol_result(legacy_dol)
        self.assertEqual(normalized["lower_optimal_dol_percent"], 100)
        self.assertEqual(normalized["upper_optimal_dol_percent"], 300)


if __name__ == "__main__":
    unittest.main()
