from io import BytesIO
import json
import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from app import app


HISTOGRAM_ROWS = [
    {"bin_center": 0.38, "burst_count": 2, "bin_width": 0.01},
    {"bin_center": 0.40, "burst_count": 8, "bin_width": 0.01},
    {"bin_center": 0.42, "burst_count": 16, "bin_width": 0.01},
    {"bin_center": 0.44, "burst_count": 8, "bin_width": 0.01},
    {"bin_center": 0.46, "burst_count": 2, "bin_width": 0.01},
]


class TestApplication(unittest.TestCase):
    def setUp(self):
        self.previous_testing = app.config["TESTING"]
        app.config["TESTING"] = True
        self.client = app.test_client()

    def tearDown(self):
        app.config["TESTING"] = self.previous_testing

    def test_all_three_tabs_load_with_tooltip_badges(self):
        pages = (
            ("/design", b"Construct Designer", b"PTS means"),
            ("/labeling", b"Labeling &amp; QC Planner", b"CF280:"),
            ("/smfret", b"smFRET &amp; Distance Analyzer", b"R0:"),
        )
        for path, heading, tooltip in pages:
            with self.subTest(path=path):
                response = self.client.get(path)
                self.assertEqual(response.status_code, 200)
                self.assertIn(heading, response.data)
                self.assertIn(tooltip, response.data)
        smfret_page = self.client.get("/smfret")
        self.assertIn(b"Histogram text file format", smfret_page.data)
        self.assertIn(b"Distance text file format", smfret_page.data)

    def test_load_example_actions_work_for_all_steps(self):
        design = self.client.post("/design/example")
        self.assertEqual(design.status_code, 200)
        self.assertIn(b"PTS-example", design.data)

        labeling = self.client.post("/labeling/example", follow_redirects=True)
        self.assertEqual(labeling.status_code, 200)
        self.assertIn(b"Stock protein concentration", labeling.data)

        smfret = self.client.post("/smfret/example", follow_redirects=True)
        self.assertEqual(smfret.status_code, 200)
        self.assertIn(b"p448+p388_glyc1.ptu", smfret.data)
        self.assertIn(b"p448+p388_unglycosylated.ptu", smfret.data)

    def test_invalid_excel_and_text_uploads_show_friendly_errors(self):
        invalid_excel = self.client.post(
            "/design/calculate",
            data={
                "scaffold": "none",
                "excel_file": (BytesIO(b"not an xlsx workbook"), "constructs.xlsx"),
            },
            content_type="multipart/form-data",
        )
        self.assertEqual(invalid_excel.status_code, 200)
        self.assertIn(b"Could not read the Excel file", invalid_excel.data)

        malformed_histogram = self.client.post(
            "/smfret",
            data={
                "sample_count": "1",
                "r0": "5.4",
                "distance_mode_0": "manual",
                "histogram_file_0": (BytesIO(b"this is not a histogram row\n"), "bad.txt"),
            },
            content_type="multipart/form-data",
        )
        self.assertEqual(malformed_histogram.status_code, 200)
        self.assertIn(b"Malformed histogram row 1", malformed_histogram.data)

    def test_csv_fasta_png_and_svg_download_routes_return_success(self):
        design_csv = self.client.post(
            "/design/download-csv",
            data={"construct_name": "test", "final_sequence": "PTST"},
        )
        design_fasta = self.client.post(
            "/design/download-fasta",
            data={"construct_name": "test", "final_sequence": "PTST"},
        )
        labeling_csv = self.client.post(
            "/labeling/download",
            data={"construct_name": "test", "dol_percent": "50", "status": "optimal"},
        )
        smfret_result = {
            "sample_name": "test-sample",
            "mean_E": 0.42,
            "R0_nm": 5.4,
            "ideal_distance_nm": 5.4,
            "calculated_distance_nm": 5.5,
            "error_nm": 0.1,
            "delta_R_nm": 0.1,
            "delta_R_percent": 100 * 0.1 / 5.4,
            "histogram_peak_E": 0.42,
            "histogram_sigma": 0.02,
            "histogram_R2": 0.98,
        }
        smfret_csv = self.client.post(
            "/smfret/download",
            data={"results_json": json.dumps([smfret_result])},
        )
        plot_data = {
            "histograms_json": json.dumps([{
                "sample_name": "test-sample",
                "rows": HISTOGRAM_ROWS,
                "fit": {
                    "mean": 0.42,
                    "sigma": 0.02,
                    "amplitude": 16,
                    "fit_available": True,
                    "r_squared": 0.98,
                },
            }]),
            "results_json": json.dumps([smfret_result]),
        }
        png = self.client.post("/smfret/download-plot", data=plot_data)
        svg = self.client.post("/smfret/download-plot-svg", data=plot_data)

        for name, response in (
            ("design CSV", design_csv),
            ("labeling CSV", labeling_csv),
            ("smFRET CSV", smfret_csv),
            ("FASTA", design_fasta),
            ("PNG", png),
            ("SVG", svg),
        ):
            with self.subTest(download=name):
                self.assertEqual(response.status_code, 200)
        self.assertEqual(design_csv.mimetype, "text/csv")
        self.assertEqual(labeling_csv.mimetype, "text/csv")
        self.assertEqual(smfret_csv.mimetype, "text/csv")
        self.assertEqual(design_fasta.mimetype, "text/plain")
        self.assertEqual(png.mimetype, "image/png")
        self.assertEqual(svg.mimetype, "image/svg+xml")


if __name__ == "__main__":
    unittest.main()
