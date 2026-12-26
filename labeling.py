"""Reaction planning and UV-Vis labeling calculations."""

from __future__ import annotations

from typing import Dict, Optional


DYE_PRESETS: Dict[str, dict] = {
    "Alexa Fluor 488": {
        "epsilon_dye": 73000.0,
        "peak_wavelength_nm": 494,
        "cf280": 0.11,
    },
    "Alexa Fluor 594": {
        "epsilon_dye": 92000.0,
        "peak_wavelength_nm": 590,
        "cf280": 0.56,
    },
    "Custom Dye": {
        "epsilon_dye": 71000.0,
        "peak_wavelength_nm": 0,
        "cf280": 0.0,
    },
}


def plan_reaction(
    protein_stock_um: float,
    reaction_volume_ul: float,
    dye_stock_mm: float,
    target_ratio: float,
) -> dict:
    """Calculate exact protein, dye, and buffer volumes for a reaction."""
    values = (protein_stock_um, reaction_volume_ul, dye_stock_mm, target_ratio)
    if any(value is None or value <= 0 for value in values):
        raise ValueError("Protein, volume, dye stock, and ratio must be positive")
    dye_to_protein_volume_factor = (
        target_ratio * protein_stock_um / (dye_stock_mm * 1000.0)
    )
    protein_ul = reaction_volume_ul / (1.0 + dye_to_protein_volume_factor)
    dye_ul = protein_ul * dye_to_protein_volume_factor
    buffer_ul = reaction_volume_ul - protein_ul - dye_ul
    final_protein_um = protein_stock_um * protein_ul / reaction_volume_ul
    final_dye_um = dye_stock_mm * 1000.0 * dye_ul / reaction_volume_ul

    dmso_percent = dye_ul / reaction_volume_ul * 100.0
    return {
        "protein_volume_ul": protein_ul,
        "dye_volume_ul": dye_ul,
        "buffer_volume_ul": max(0.0, buffer_ul),
        "protein_ul": protein_ul,
        "dye_ul": dye_ul,
        "buffer_ul": max(0.0, buffer_ul),
        "final_dye_um": final_dye_um,
        "final_protein_um": final_protein_um,
        "dmso_percent": dmso_percent,
        "dmso_warning": dmso_percent > 5.0,
        "dye_volume_warning": dye_ul < 1.0,
    }


def calculate_protein_concentration(
    a280: float,
    protein_epsilon: float,
    path_length_cm: float = 1.0,
    molecular_weight_da: Optional[float] = None,
) -> dict:
    """Calculate stock concentration from A280, optionally including mass units."""
    if a280 is None or a280 < 0:
        raise ValueError("A280 must be non-negative")
    if protein_epsilon is None or protein_epsilon <= 0:
        raise ValueError("Protein extinction coefficient must be positive")
    if path_length_cm is None or path_length_cm <= 0:
        raise ValueError("Path length must be positive")
    if molecular_weight_da is not None and molecular_weight_da <= 0:
        raise ValueError("Molecular weight must be positive when provided")

    concentration_m = a280 / (protein_epsilon * path_length_cm)
    result = {
        "protein_concentration_m": concentration_m,
        "protein_concentration_um": concentration_m * 1_000_000.0,
        "concentration_um": concentration_m * 1_000_000.0,
        "molecular_weight_da": molecular_weight_da,
        "concentration_mg_ml": (
            concentration_m * molecular_weight_da
            if molecular_weight_da is not None
            else None
        ),
    }
    return result


def calculate_dol(
    a280: float,
    adye: float,
    protein_epsilon: float,
    dye_epsilon: float,
    cf280: float,
    path_length_cm: float = 1.0,
    number_of_sites: int = 1,
) -> dict:
    """Calculate corrected protein/dye concentrations and DOL percentage."""
    for name, value in (
        ("A280", a280), ("Adye", adye), ("protein epsilon", protein_epsilon),
        ("dye epsilon", dye_epsilon), ("path length", path_length_cm),
    ):
        if value is None or value < 0:
            raise ValueError(f"{name} must be non-negative")
    if protein_epsilon <= 0 or dye_epsilon <= 0 or path_length_cm <= 0:
        raise ValueError("Extinction coefficients and path length must be positive")
    if cf280 < 0:
        raise ValueError("CF280 must be non-negative")
    if number_of_sites not in (1, 2):
        raise ValueError("Number of labeling sites must be 1 or 2")

    corrected_absorbance = a280 - adye * cf280
    if corrected_absorbance <= 0:
        raise ValueError(
            "Corrected absorbance (A280 - A_dye * CF280) must be greater than zero."
        )
    protein_concentration_m = corrected_absorbance / (protein_epsilon * path_length_cm)
    if protein_concentration_m <= 0:
        raise ValueError("Corrected protein concentration must be positive.")
    dye_concentration_m = adye / (dye_epsilon * path_length_cm)
    dye_per_protein = dye_concentration_m / protein_concentration_m
    dol_percent = 100.0 * dye_per_protein
    target_dol_percent = number_of_sites * 100.0
    lower_optimal_dol_percent = target_dol_percent * 0.5
    upper_optimal_dol_percent = target_dol_percent * 1.5
    if dol_percent < lower_optimal_dol_percent:
        status = "under-labeled"
    elif dol_percent <= upper_optimal_dol_percent:
        status = "optimal"
    else:
        status = "over-labeled"
    return {
        "protein_concentration_m": protein_concentration_m,
        "dye_concentration_m": dye_concentration_m,
        "protein_concentration_um": protein_concentration_m * 1_000_000.0,
        "dye_concentration_um": dye_concentration_m * 1_000_000.0,
        "protein_dye_ratio": f"1 : {dye_per_protein:.2f}",
        "dye_per_protein": dye_per_protein,
        "dol_percent": dol_percent,
        "dol_percentage": dol_percent,
        "status": status,
        "qc_status": status,
        "corrected_protein_concentration": protein_concentration_m,
        "corrected_absorbance": corrected_absorbance,
        "number_of_sites": number_of_sites,
        "target_dol_percent": target_dol_percent,
        "lower_optimal_dol_percent": lower_optimal_dol_percent,
        "upper_optimal_dol_percent": upper_optimal_dol_percent,
    }


def calculate_degree_of_labeling(
    a280: float,
    adye: float,
    protein_epsilon: float,
    dye_epsilon: float,
    cf280: float,
    path_length_cm: float = 1.0,
    number_of_sites: int = 1,
) -> dict:
    return calculate_dol(
        a280,
        adye,
        protein_epsilon,
        dye_epsilon,
        cf280,
        path_length_cm,
        number_of_sites,
    )


def normalize_dol_result(result: Optional[dict]) -> Optional[dict]:
    """Fill DOL range fields missing from results stored in older session cookies."""
    if result is None:
        return None
    normalized = dict(result)
    try:
        number_of_sites = int(normalized.get("number_of_sites", 1))
    except (TypeError, ValueError):
        number_of_sites = 1
    if number_of_sites not in (1, 2):
        number_of_sites = 1
    target_dol_percent = number_of_sites * 100.0
    normalized.setdefault("number_of_sites", number_of_sites)
    normalized.setdefault("target_dol_percent", target_dol_percent)
    normalized.setdefault("lower_optimal_dol_percent", target_dol_percent * 0.5)
    normalized.setdefault("upper_optimal_dol_percent", target_dol_percent * 1.5)
    return normalized
