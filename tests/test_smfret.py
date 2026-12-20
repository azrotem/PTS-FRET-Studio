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


class TestSmFret(unittest.TestCase):
    def test_fret_distance(self):
        self.assertAlmostEqual(fret_to_distance(0.5, 5.4), 5.4)
        with self.assertRaises(ValueError):
            fret_to_distance(0)

    def test_static_ideal_distance_and_efficiency_validation(self):
        self.assertAlmostEqual(calculate_ideal_distance(0.5, 5.4), 5.4)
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

    def test_parse_histogram_mathematica_txt_with_crlf_and_blank_lines(self):
        text = "\r\n { -0.195, 0, 0.01 }\r\n\r\n{0.425, 12, 0.01}\r\n"
        rows = parse_histogram_txt(StringIO(text))
        self.assertEqual(len(rows), 2)
        self.assertAlmostEqual(rows[0]["bin_center"], -0.195)
        self.assertEqual(rows[0]["burst_count"], 0)
        self.assertAlmostEqual(rows[1]["bin_width"], 0.01)

    def test_parse_distance_mathematica_txt_with_quotes_braces_and_crlf(self):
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

    def test_parsers_reject_malformed_rows_clearly(self):
        with self.assertRaisesRegex(ValueError, "histogram row 1"):
            parse_histogram_txt("{0.2, not-a-number, 0.01}")
        with self.assertRaisesRegex(ValueError, "distance row 1"):
            parse_distance_txt('{"sample.ptu", 0.4, 6.0}')

    def test_fit_histogram_peak(self):
        histogram = [
            {"bin_center": center, "burst_count": count, "bin_width": 0.01}
            for center, count in ((0.38, 2), (0.40, 8), (0.42, 16), (0.44, 8), (0.46, 2))
        ]
        result = fit_histogram_peak(histogram)
        self.assertAlmostEqual(result["mean"], 0.42, delta=0.02)

    def test_manual_distance_route_falls_back_to_histogram_peak(self):
        histogram_text = (
            "{0.38, 2, 0.01}\n"
            "{0.40, 8, 0.01}\n"
            "{0.42, 16, 0.01}\n"
            "{0.44, 8, 0.01}\n"
            "{0.46, 2, 0.01}\n"
        )
        histogram_rows = parse_histogram_txt(histogram_text)
        peak = fit_histogram_peak(histogram_rows)["mean"]
        response = app.test_client().post(
            "/smfret",
            data={
                "histogram_file": (BytesIO(histogram_text.encode()), "histogram.txt"),
                "distance_mode": "manual",
                "sample_name": "manual-sample",
                "calculated_distance_nm": "6.25",
                "error_nm": "0.12",
                "mean_E": "",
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

    def test_uploaded_distance_route_and_invalid_efficiency_message(self):
        client = app.test_client()
        histogram = "{0.4, 2, 0.01}\n{0.5, 10, 0.01}\n{0.6, 2, 0.01}\n"
        valid = client.post(
            "/smfret",
            data={
                "histogram_file": (BytesIO(histogram.encode()), "hist.txt"),
                "distance_file": (
                    BytesIO(b'{"uploaded-sample.ptu", 0.45, 6.1, 0.2}\r\n'),
                    "sample_Dist.txt",
                ),
                "distance_mode": "upload",
                "r0": "5.4",
            },
            content_type="multipart/form-data",
        )
        self.assertEqual(valid.status_code, 200)
        self.assertIn(b"uploaded-sample.ptu", valid.data)
        self.assertIn(b"Download CSV", valid.data)
        self.assertIn(b"Download Plot (PNG)", valid.data)

        invalid = client.post(
            "/smfret",
            data={
                "histogram_file": (BytesIO(histogram.encode()), "hist.txt"),
                "distance_mode": "manual",
                "sample_name": "invalid-E",
                "calculated_distance_nm": "6",
                "error_nm": "0.1",
                "mean_E": "1",
                "r0": "5.4",
            },
            content_type="multipart/form-data",
        )
        self.assertEqual(invalid.status_code, 200)
        self.assertIn(b"Mean FRET efficiency must be strictly between 0 and 1", invalid.data)

    def test_download_csv_includes_requested_columns(self):
        client = app.test_client()
        response = client.post(
            "/smfret/download",
            data={
                "results_json": (
                    '[{"sample_name":"x","ideal_distance_nm":5.4,'
                    '"calculated_distance_nm":5.5,"error_nm":0.1,'
                    '"mean_E":0.5,"R0_nm":5.4}]'
                ),
            },
        )
        self.assertEqual(response.status_code, 200)
        self.assertIn(
            b"sample_name,ideal_distance_nm,calculated_distance_nm,error_nm,mean_E,R0_nm",
            response.data,
        )

    def test_download_plot_returns_png(self):
        histogram = [
            {"bin_center": center, "burst_count": count, "bin_width": 0.01}
            for center, count in ((0.38, 2), (0.40, 8), (0.42, 16), (0.44, 8), (0.46, 2))
        ]
        result = [{
            "sample_name": "sample.ptu",
            "mean_E": 0.42,
            "R0_nm": 5.4,
            "ideal_distance_nm": calculate_ideal_distance(0.42, 5.4),
            "calculated_distance_nm": 6.2,
            "error_nm": 0.1,
        }]
        response = app.test_client().post(
            "/smfret/download-plot",
            data={
                "histogram_json": json.dumps(histogram),
                "results_json": json.dumps(result),
            },
        )
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.mimetype, "image/png")
        self.assertTrue(response.data.startswith(b"\x89PNG\r\n\x1a\n"))

    def test_wlc_model(self):
        result = wlc_model(10, 1)
        self.assertGreater(result, 0)
        with self.assertRaises(ValueError):
            wlc_model(-1, 1)

    def test_load_sample_csv(self):
        sample_path = PROJECT_ROOT / "sample_data" / "sample_smfret.csv"
        rows = load_smfret_csv(sample_path)
        self.assertEqual(len(rows), 18)
        self.assertEqual(rows[0]["construct"], "PTS-50")

    def test_example_route_loads_both_sample_text_files(self):
        response = app.test_client().get("/smfret?example=1")
        self.assertEqual(response.status_code, 200)
        self.assertIn(b"p448+p388_glyc1.ptu", response.data)
        self.assertIn(b"FRET Histogram", response.data)
        self.assertIn(b"Distance Comparison", response.data)


if __name__ == "__main__":
    unittest.main()
