from io import BytesIO, StringIO
import json
import sys
import unittest
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from app import app
from smfret import (
    calculate_ideal_distance,
    fit_gaussian_histogram,
    fit_histogram_peak,
    fret_to_distance,
    load_smfret_csv,
    parse_distance_txt,
    parse_histogram_txt,
    wlc_model,
)


HISTOGRAM_TEXT = (
    "{0.38, 2, 0.01}\n"
    "{0.40, 8, 0.01}\n"
    "{0.42, 16, 0.01}\n"
    "{0.44, 8, 0.01}\n"
    "{0.46, 2, 0.01}\n"
)


class TestSmFret(unittest.TestCase):
    def test_fret_distance_and_static_ideal_distance(self):
        self.assertAlmostEqual(fret_to_distance(0.5, 5.4), 5.4)
        self.assertAlmostEqual(calculate_ideal_distance(0.5, 5.4), 5.4)
        with self.assertRaises(ValueError):
            fret_to_distance(0)

    def test_static_ideal_distance_rejects_invalid_efficiencies(self):
        for efficiency in (0, -0.1, 1, 1.1):
            with self.subTest(efficiency=efficiency):
                with self.assertRaisesRegex(ValueError, "strictly between 0 and 1"):
                    calculate_ideal_distance(efficiency, 5.4)

    def test_gaussian_fit(self):
        rng = np.random.default_rng(42)
        values = rng.normal(0.7, 0.05, 500)
        result = fit_gaussian_histogram(values)
        self.assertAlmostEqual(result["mean"], 0.7, delta=0.05)
        self.assertGreater(result["sigma"], 0)

    def test_parse_histogram_text_with_crlf_and_blank_lines(self):
        text = "\r\n { -0.195, 0, 0.01 }\r\n\r\n{0.425, 12, 0.01}\r\n"
        rows = parse_histogram_txt(StringIO(text))
        self.assertEqual(len(rows), 2)
        self.assertAlmostEqual(rows[0]["bin_center"], -0.195)
        self.assertEqual(rows[0]["burst_count"], 0)
        self.assertAlmostEqual(rows[1]["bin_width"], 0.01)

    def test_parse_distance_text_with_quotes_and_crlf(self):
        text = (
            '\r\n {"p448+p388_glyc1.ptu", 0.428987, 6.652243, 0.176465}\r\n'
            '{"sample_two.ptu", 0.51, 5.8, 0.2}\r\n'
        )
        rows = parse_distance_txt(StringIO(text))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["sample_name"], "p448+p388_glyc1.ptu")
        self.assertAlmostEqual(rows[0]["mean_E"], 0.428987)
        self.assertAlmostEqual(rows[0]["calculated_distance_nm"], 6.652243)
        self.assertAlmostEqual(rows[0]["error_nm"], 0.176465)

    def test_parsers_reject_malformed_and_swapped_rows(self):
        with self.assertRaisesRegex(ValueError, "histogram row 1"):
            parse_histogram_txt("{0.2, not-a-number, 0.01}")
        with self.assertRaisesRegex(ValueError, "may be a distance file"):
            parse_histogram_txt('{"sample.ptu", 0.4, 6.0, 0.2}')
        with self.assertRaisesRegex(ValueError, "may be a histogram file"):
            parse_distance_txt("{0.4, 10, 0.01}")

    def test_fit_histogram_peak_reports_fit_quality(self):
        histogram = [
            {"bin_center": center, "burst_count": count, "bin_width": 0.01}
            for center, count in (
                (0.38, 2), (0.40, 8), (0.42, 16), (0.44, 8), (0.46, 2)
            )
        ]
        result = fit_histogram_peak(histogram)
        self.assertAlmostEqual(result["mean"], 0.42, delta=0.02)
        self.assertTrue(result["fit_available"])
        self.assertIsNotNone(result["r_squared"])
        self.assertGreaterEqual(result["r_squared"], 0.0)

    def test_manual_distance_uses_histogram_peak_when_mean_e_is_omitted(self):
        peak = fit_histogram_peak(parse_histogram_txt(HISTOGRAM_TEXT))["mean"]
        response = app.test_client().post(
            "/smfret",
            data={
                "sample_count": "1",
                "histogram_file_0": (BytesIO(HISTOGRAM_TEXT.encode()), "histogram.txt"),
                "distance_mode_0": "manual",
                "sample_name_0": "manual-sample",
                "calculated_distance_nm_0": "6.25",
                "error_nm_0": "0.12",
                "mean_E_0": "",
                "r0": "5.4",
            },
            content_type="multipart/form-data",
        )
        page = response.get_data(as_text=True)
        self.assertEqual(response.status_code, 200)
        self.assertIn("manual-sample", page)
        self.assertIn(f"{peak:.6f}", page)
        self.assertIn(f"{calculate_ideal_distance(peak, 5.4):.3f}", page)
        self.assertIn("6.250 &plusmn; 0.120", page)

    def test_multiple_uploaded_and_manual_samples_are_analyzed_together(self):
        client = app.test_client()
        second_histogram = (
            "{0.48, 2, 0.01}\n{0.50, 8, 0.01}\n{0.52, 16, 0.01}\n"
            "{0.54, 8, 0.01}\n{0.56, 2, 0.01}\n"
        )
        response = client.post(
            "/smfret",
            data={
                "sample_count": "2",
                "r0": "5.4",
                "include_gaussian": "1",
                "histogram_file_0": (BytesIO(HISTOGRAM_TEXT.encode()), "hist_one.txt"),
                "distance_mode_0": "upload",
                "distance_file_0": (
                    BytesIO(b'{"uploaded-sample.ptu", 0.42, 6.1, 0.2}\r\n'),
                    "sample_one_Dist.txt",
                ),
                "histogram_file_1": (BytesIO(second_histogram.encode()), "hist_two.txt"),
                "distance_mode_1": "manual",
                "sample_name_1": "manual-two",
                "calculated_distance_nm_1": "5.8",
                "error_nm_1": "0.15",
                "mean_E_1": "0.52",
            },
            content_type="multipart/form-data",
        )
        page = response.get_data(as_text=True)
        self.assertEqual(response.status_code, 200)
        self.assertIn("uploaded-sample.ptu", page)
        self.assertIn("manual-two", page)
        self.assertIn("ΔR (nm)", page)
        self.assertIn("Gaussian R²", page)
        self.assertIn("Normalized FRET Histograms", page)
        self.assertIn("Download Plot (SVG)", page)
        self.assertIn("name=\"histograms_json\"", page)

    def test_invalid_efficiency_and_swapped_upload_show_clear_errors(self):
        client = app.test_client()
        invalid_e = client.post(
            "/smfret",
            data={
                "sample_count": "1",
                "histogram_file_0": (BytesIO(HISTOGRAM_TEXT.encode()), "hist.txt"),
                "distance_mode_0": "manual",
                "sample_name_0": "invalid-E",
                "calculated_distance_nm_0": "6",
                "error_nm_0": "0.1",
                "mean_E_0": "1",
                "r0": "5.4",
            },
            content_type="multipart/form-data",
        )
        self.assertIn(b"Mean FRET efficiency must be strictly between 0 and 1", invalid_e.data)

        swapped = client.post(
            "/smfret",
            data={
                "sample_count": "1",
                "histogram_file_0": (
                    BytesIO(b'{"swapped.ptu", 0.4, 6.0, 0.2}\n'),
                    "wrong_histogram.txt",
                ),
                "distance_mode_0": "manual",
                "sample_name_0": "x",
                "calculated_distance_nm_0": "6",
                "error_nm_0": "0.1",
                "r0": "5.4",
            },
            content_type="multipart/form-data",
        )
        self.assertIn(b"may be a distance file", swapped.data)

        swapped_distance = client.post(
            "/smfret",
            data={
                "sample_count": "1",
                "histogram_file_0": (BytesIO(HISTOGRAM_TEXT.encode()), "valid_histogram.txt"),
                "distance_mode_0": "upload",
                "distance_file_0": (
                    BytesIO(b"{0.4, 10, 0.01}\n"),
                    "wrong_distance.txt",
                ),
                "r0": "5.4",
            },
            content_type="multipart/form-data",
        )
        self.assertIn(b"may be a histogram file", swapped_distance.data)

    def test_download_csv_includes_delta_columns(self):
        row = {
            "sample_name": "x",
            "ideal_distance_nm": 5.4,
            "calculated_distance_nm": 5.5,
            "error_nm": 0.1,
            "delta_R_nm": 0.1,
            "delta_R_percent": 100 * 0.1 / 5.4,
            "mean_E": 0.5,
            "R0_nm": 5.4,
            "histogram_peak_E": 0.5,
            "histogram_sigma": 0.05,
            "histogram_R2": 0.98,
        }
        response = app.test_client().post(
            "/smfret/download",
            data={"results_json": json.dumps([row])},
        )
        self.assertEqual(response.status_code, 200)
        self.assertIn(b"delta_R_nm,delta_R_percent", response.data)
        self.assertIn(b"x,5.4,5.5,0.1,0.1", response.data)

    def test_png_and_editable_svg_downloads(self):
        rows = parse_histogram_txt(HISTOGRAM_TEXT)
        histogram = {
            "sample_name": "sample.ptu",
            "rows": rows,
            "fit": fit_histogram_peak(rows),
        }
        ideal = calculate_ideal_distance(0.42, 5.4)
        result = {
            "sample_name": "sample.ptu",
            "mean_E": 0.42,
            "R0_nm": 5.4,
            "ideal_distance_nm": ideal,
            "calculated_distance_nm": 6.2,
            "error_nm": 0.1,
            "delta_R_nm": 6.2 - ideal,
            "delta_R_percent": (6.2 - ideal) / ideal * 100,
            "histogram_peak_E": 0.42,
            "histogram_sigma": 0.02,
            "histogram_R2": 0.99,
            "histogram_index": 0,
        }
        data = {
            "histograms_json": json.dumps([histogram]),
            "results_json": json.dumps([result]),
            "include_gaussian": "1",
        }
        client = app.test_client()
        png = client.post("/smfret/download-plot", data=data)
        self.assertEqual(png.status_code, 200)
        self.assertEqual(png.mimetype, "image/png")
        self.assertTrue(png.data.startswith(b"\x89PNG\r\n\x1a\n"))

        svg = client.post("/smfret/download-plot-svg", data=data)
        self.assertEqual(svg.status_code, 200)
        self.assertEqual(svg.mimetype, "image/svg+xml")
        self.assertIn(b"<svg", svg.data)
        self.assertIn(b"<text", svg.data)

    def test_example_route_loads_two_sample_pairs(self):
        response = app.test_client().get("/smfret?example=1")
        self.assertEqual(response.status_code, 200)
        self.assertIn(b"p448+p388_glyc1.ptu", response.data)
        self.assertIn(b"p448+p388_unglycosylated.ptu", response.data)
        self.assertIn(b"Normalized FRET Histograms", response.data)
        self.assertIn(b"Distance Comparison", response.data)

    def test_wlc_model_and_load_sample_csv(self):
        self.assertGreater(wlc_model(10, 1), 0)
        with self.assertRaises(ValueError):
            wlc_model(-1, 1)
        sample_path = PROJECT_ROOT / "sample_data" / "sample_smfret.csv"
        rows = load_smfret_csv(sample_path)
        self.assertEqual(len(rows), 18)
        self.assertEqual(rows[0]["construct"], "PTS-50")


if __name__ == "__main__":
    unittest.main()
