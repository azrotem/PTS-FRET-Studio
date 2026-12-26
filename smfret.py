"""smFRET histogram fitting and polymer modeling."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Iterable, TextIO

import numpy as np
from scipy.optimize import curve_fit


def gaussian(x, mean: float, sigma: float, amplitude: float) -> np.ndarray:
    sigma = abs(sigma)
    if sigma == 0:
        sigma = np.finfo(float).eps
    return amplitude * np.exp(-0.5 * ((np.asarray(x) - mean) / sigma) ** 2)


def gaussian_function(x, mean: float, sigma: float, amplitude: float = 1.0) -> np.ndarray:
    return gaussian(x, mean, sigma, amplitude)


def fret_to_distance(fret_efficiency: float, r0_nm: float = 5.4) -> float:
    efficiency = float(fret_efficiency)
    if not 0 < efficiency < 1:
        raise ValueError("FRET efficiency must be strictly between 0 and 1")
    if r0_nm <= 0:
        raise ValueError("Forster radius must be positive")
    return r0_nm * ((1.0 / efficiency) - 1.0) ** (1.0 / 6.0)


def calculate_ideal_distance(mean_E: float, R0_nm: float = 5.4) -> float:
    """Calculate static Förster distance for a validated mean FRET efficiency."""
    try:
        efficiency = float(mean_E)
        forster_radius = float(R0_nm)
    except (TypeError, ValueError) as exc:
        raise ValueError("Mean FRET efficiency and R0 must be numeric.") from exc
    if not np.isfinite(efficiency) or not 0 < efficiency < 1:
        raise ValueError("Mean FRET efficiency must be strictly between 0 and 1.")
    if not np.isfinite(forster_radius) or forster_radius <= 0:
        raise ValueError("Förster radius R0 must be a positive finite number.")
    return fret_to_distance(efficiency, forster_radius)


def _read_text(source: str | Path | TextIO) -> str:
    if hasattr(source, "read"):
        content = source.read()
    elif isinstance(source, Path):
        content = source.read_text(encoding="utf-8-sig")
    elif isinstance(source, str):
        source_path = Path(source)
        if "\n" not in source and "\r" not in source and source_path.is_file():
            content = source_path.read_text(encoding="utf-8-sig")
        else:
            content = source
    else:
        content = Path(source).read_text(encoding="utf-8-sig")
    if isinstance(content, bytes):
        content = content.decode("utf-8-sig")
    return content


def parse_histogram_txt(source: str | Path | TextIO) -> list[dict]:
    """Parse Mathematica rows of {bin_center, burst_count, bin_width}."""
    rows = []
    for line_number, raw_line in enumerate(_read_text(source).splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if not (line.startswith("{") and line.endswith("}")):
            raise ValueError(f"Malformed histogram row {line_number}: expected {{center, count, width}}.")
        values = [value.strip() for value in line[1:-1].split(",")]
        if len(values) != 3:
            if len(values) == 4:
                raise ValueError(
                    f"Malformed histogram row {line_number}: found 4 fields; "
                    "this may be a distance file (histograms require 3 numeric fields)."
                )
            raise ValueError(f"Malformed histogram row {line_number}: expected exactly 3 numeric values.")
        try:
            center, count, width = (float(value) for value in values)
        except ValueError as exc:
            raise ValueError(f"Malformed histogram row {line_number}: values must be numeric.") from exc
        if not all(np.isfinite(value) for value in (center, count, width)):
            raise ValueError(f"Malformed histogram row {line_number}: values must be finite.")
        if count < 0:
            raise ValueError(f"Malformed histogram row {line_number}: burst count cannot be negative.")
        if width <= 0:
            raise ValueError(f"Malformed histogram row {line_number}: bin width must be positive.")
        rows.append({
            "bin_center": center,
            "burst_count": count,
            "bin_width": width,
        })
    if not rows:
        raise ValueError("Histogram file contains no data rows.")
    return rows


def parse_distance_txt(source: str | Path | TextIO) -> list[dict]:
    """Parse Mathematica rows of {sample_name, mean_E, distance_nm, error_nm}."""
    rows = []
    for line_number, raw_line in enumerate(_read_text(source).splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if not (line.startswith("{") and line.endswith("}")):
            raise ValueError(f"Malformed distance row {line_number}: expected {{name, mean_E, distance, error}}.")
        try:
            values = next(csv.reader([line[1:-1]], skipinitialspace=True))
        except csv.Error as exc:
            raise ValueError(f"Malformed distance row {line_number}: could not parse values.") from exc
        if len(values) != 4:
            if len(values) == 3:
                raise ValueError(
                    f"Malformed distance row {line_number}: found 3 fields; "
                    "this may be a histogram file (distance rows require 4 fields)."
                )
            raise ValueError(f"Malformed distance row {line_number}: expected exactly 4 values.")
        sample_name = values[0].strip().strip('"').strip("'")
        if not sample_name:
            raise ValueError(f"Malformed distance row {line_number}: sample name cannot be empty.")
        try:
            mean_e = float(values[1]) if values[1].strip() else None
            distance_nm = float(values[2])
            error_nm = float(values[3])
        except ValueError as exc:
            raise ValueError(f"Malformed distance row {line_number}: numeric values are invalid.") from exc
        numeric_values = [value for value in (mean_e, distance_nm, error_nm) if value is not None]
        if not all(np.isfinite(value) for value in numeric_values):
            raise ValueError(f"Malformed distance row {line_number}: values must be finite.")
        if distance_nm < 0 or error_nm < 0:
            raise ValueError(f"Malformed distance row {line_number}: distance and error cannot be negative.")
        rows.append({
            "sample_name": sample_name,
            "mean_E": mean_e,
            "calculated_distance_nm": distance_nm,
            "error_nm": error_nm,
        })
    if not rows:
        raise ValueError("Distance file contains no data rows.")
    return rows


def fit_histogram_peak(histogram_rows: Iterable[dict]) -> dict:
    """Fit a Gaussian to histogram bins and return its peak efficiency."""
    centers = np.asarray([row["bin_center"] for row in histogram_rows], dtype=float)
    counts = np.asarray([row["burst_count"] for row in histogram_rows], dtype=float)
    finite = np.isfinite(centers) & np.isfinite(counts)
    all_centers, all_counts = centers[finite], counts[finite]
    valid = finite & (counts > 0)
    if not np.any(valid):
        raise ValueError("Histogram has no positive burst counts to fit.")
    centers, counts = centers[valid], counts[valid]
    peak_index = int(np.argmax(counts))
    fallback_mean = float(centers[peak_index])
    if len(centers) < 4 or np.allclose(centers, centers[0]):
        return {
            "mean": fallback_mean,
            "sigma": 0.0,
            "amplitude": float(counts[peak_index]),
            "fit_available": False,
            "r_squared": None,
        }

    weighted_mean = float(np.average(centers, weights=counts))
    weighted_sigma = float(np.sqrt(np.average((centers - weighted_mean) ** 2, weights=counts)))
    try:
        params, _ = curve_fit(
            gaussian,
            centers,
            counts,
            p0=(weighted_mean, max(weighted_sigma, 0.01), float(np.max(counts))),
            bounds=([0.0, 0.001, 0.0], [1.0, 2.0, np.inf]),
            maxfev=10000,
        )
        mean, sigma, amplitude = (float(value) for value in params)
        fitted_counts = gaussian(all_centers, mean, sigma, amplitude)
        residual_sum = float(np.sum((all_counts - fitted_counts) ** 2))
        total_sum = float(np.sum((all_counts - np.mean(all_counts)) ** 2))
        r_squared = 1.0 - residual_sum / total_sum if total_sum > 0 else 1.0
        return {
            "mean": mean,
            "sigma": abs(sigma),
            "amplitude": amplitude,
            "fit_available": True,
            "r_squared": r_squared,
        }
    except (RuntimeError, ValueError, FloatingPointError):
        return {
            "mean": fallback_mean,
            "sigma": 0.0,
            "amplitude": float(counts[peak_index]),
            "fit_available": False,
            "r_squared": None,
        }


def distance_to_fret(distance_nm: float, r0_nm: float = 5.4) -> float:
    if distance_nm < 0 or r0_nm <= 0:
        raise ValueError("Distance and Forster radius must be positive")
    ratio = r0_nm / distance_nm
    if not np.isfinite(ratio):
        return 0.0
    return 1.0 / (1.0 + ratio ** 6)


def fit_gaussian_histogram(
    efficiencies: Iterable[float],
    bins: int = 20,
) -> dict:
    values = np.asarray(list(efficiencies), dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        raise ValueError("FRET efficiencies are empty")
    if np.min(values) < 0 or np.max(values) > 1:
        raise ValueError("FRET efficiencies must be between 0 and 1")

    counts, edges = np.histogram(values, bins=bins, range=(0.0, 1.0), density=True)
    centers = (edges[:-1] + edges[1:]) / 2
    initial_sigma = max(float(np.std(values)), 0.01)
    initial_mean = float(np.clip(np.mean(values), 0.01, 0.99))
    initial_amplitude = max(float(np.max(counts)), 1.0)
    try:
        popt, _ = curve_fit(
            gaussian,
            centers,
            counts,
            p0=(initial_mean, initial_sigma, initial_amplitude),
            bounds=([0.0, 0.001, 0.0], [1.0, 2.0, np.inf]),
            maxfev=10000,
        )
        mean, sigma, amplitude = map(float, popt)
    except Exception:
        mean, sigma = float(np.mean(values)), float(np.std(values))
        amplitude = float(initial_amplitude)

    return {
        "mean": mean,
        "sigma": abs(sigma),
        "amplitude": amplitude,
        "E_mean": mean,
        "std": abs(sigma),
    }


def fit_gaussian(efficiencies: Iterable[float], bins: int = 20) -> dict:
    return fit_gaussian_histogram(efficiencies, bins)


def wlc_model(contour_length_nm: float, persistence_length_nm: float) -> float:
    """WLC mean-squared end-to-end length approximation."""
    contour_length_nm = float(contour_length_nm)
    persistence_length_nm = float(persistence_length_nm)
    if contour_length_nm < 0 or persistence_length_nm <= 0:
        raise ValueError("Contour and persistence lengths must be positive")
    lp = persistence_length_nm
    return 2.0 * lp ** 2 * (
        contour_length_nm / lp - 1.0 + np.exp(-contour_length_nm / lp)
    )


def wlc_fret_efficiency(sequence_length: float, lp_nm: float, r0_nm: float = 5.4) -> float:
    length_nm = float(sequence_length) * 0.38
    rms_nm = np.sqrt(wlc_model(length_nm, lp_nm))
    if rms_nm <= 0:
        return 0.0
    ratio = r0_nm / rms_nm
    return 1.0 / (1.0 + ratio ** 6)


def fit_wlc(
    sequence_lengths: Iterable[float],
    fret_efficiencies: Iterable[float],
    r0_nm: float = 5.4,
) -> dict:
    lengths = np.asarray(list(sequence_lengths), dtype=float)
    efficiencies = np.asarray(list(fret_efficiencies), dtype=float)
    if lengths.size != efficiencies.size or lengths.size < 2:
        raise ValueError("Need at least two paired sequence length and FRET values")
    if np.any(lengths <= 0) or np.any(efficiencies <= 0) or np.any(efficiencies >= 1):
        raise ValueError("Lengths must be positive and efficiencies must be between 0 and 1")
    r_measured = np.array([
        fret_to_distance(float(e), r0_nm) for e in efficiencies
    ])

    def rms_distance(n: np.ndarray, lp: float) -> np.ndarray:
        l_contour = n * 0.38
        return np.sqrt(np.asarray([
            wlc_model(float(l), lp) for l in l_contour
        ], dtype=float))

    try:
        popt, _ = curve_fit(
            rms_distance,
            lengths,
            r_measured,
            p0=(1.0,),
            bounds=(0.05, 100.0),
            maxfev=10000,
        )
        lp = float(popt[0])
    except Exception:
        candidates = np.logspace(-2, 2, 1000)
        lp = float(candidates[
            int(np.argmin([np.sum((rms_distance(lengths, c) - r_measured) ** 2) for c in candidates]))
        ])
    return {
        "persistence_length_nm": lp,
        "lp_nm": lp,
    }


def load_smfret_csv(path: str | Path) -> list[dict]:
    with open(path, "r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {"construct", "sequence_length", "fret_efficiency"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("CSV must contain construct, sequence_length, and fret_efficiency")
        rows = []
        for row in reader:
            rows.append({
                "construct": row["construct"].strip(),
                "sequence_length": float(row["sequence_length"]),
                "fret_efficiency": float(row["fret_efficiency"]),
            })
    return rows


calculate_fret_distance = fret_to_distance
fit_gaussian_curve = fit_gaussian_histogram
fit_wlc_model = fit_wlc
parse_histogram_file = parse_histogram_txt
parse_distance_file = parse_distance_txt
calculate_static_forster_distance = calculate_ideal_distance
