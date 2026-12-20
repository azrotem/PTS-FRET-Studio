"""Construct design calculations for PTS-FRET Studio."""

from __future__ import annotations

from typing import Iterable, Optional


STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")

SCAFFOLDS = {
    "none": "",
    "hek": (
        "PKIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPDKLEEKFPQVAATGDGPDIIFWAHDRFGGYAQSGLLAEITPDKAFQDKLYPFTWDAVRYNGKLIAYPIAVEALSLIYNKDLLPNPPKTWEEIPALDKELKAKGKSALMFNLQEPYFTWPLIAADGGYAFKYENGKYDIKDVGVDNAGAKAGLTFLVDLIKNKHMNADTDYSIAEAAFNKGETAMTINGPWAWSNIDTSKVNYGVTVLPTFKGQPSKPFVGVLSAGINAASPNKELAKEFLENYLLTDEGLEAVNKDKPLGAVALKSYEEELAKDPRIAATMENAQKGEIMPNIPQMSAFWYAVRTAVINAASGRQTVDEALKDAQTLEVLFQGPCGG-[PTS]-LPQTGGHHHHHH"
    ),
    "bac": (
        "KIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPDKLEEKFPQVAATGDGPDIIFWAHDRFGGYAQSGLLAEITPDKAFQDKLYPFTWDAVRYNGKLIAYPIAVEALSLIYNKDLLPNPPKTWEEIPALDKELKAKGKSALMFNLQEPYFTWPLIAADGGYAFKYENGKYDIKDVGVDNAGAKAGLTFLVDLIKNKHMNADTDYSIAEAAFNKGETAMTINGPWAWSNIDTSKVNYGVTVLPTFKGQPSKPFVGVLSAGINAASPNKELAKEFLENYLLTDEGLEAVNKDKPLGAVALKSYEEELAKDPRIAATMENAQKGEIMPNIPQMSAFWYAVRTAVINAASGRQTVDEALKDAQTLEVLFQGPCGG-[PTS]-LPQTGGHHHHHH"
    ),
}

AMINO_ACID_MASSES = {
    "A": 89.0935, "R": 174.2017, "N": 132.1184, "D": 133.1032,
    "C": 121.1582, "E": 147.1299, "Q": 146.1451, "G": 75.0669,
    "H": 155.1552, "I": 131.1736, "L": 131.1736, "K": 146.1882,
    "M": 149.2124, "F": 165.1891, "P": 115.1310, "S": 105.0926,
    "T": 119.1192, "W": 204.2252, "Y": 181.1885, "V": 117.1469,
}


def apply_scaffold(pts_sequence: str, scaffold: str = "none") -> str:
    """Insert a validated PTS sequence into a named scaffold template."""
    pts_sequence = validate_sequence(pts_sequence)
    if scaffold in SCAFFOLDS:
        template = SCAFFOLDS[scaffold]
    else:
        template = scaffold
    if not template:
        return pts_sequence
    if template.count("[PTS]") != 1:
        raise ValueError("Scaffold must contain exactly one [PTS] placeholder")
    assembled = template.replace("[PTS]", pts_sequence)
    assembled = "".join(assembled.replace("-", "").split()).upper()
    return validate_sequence(assembled)


PKA = {
    "NTERM": 9.69, "CTERM": 2.34,
    "D": 3.86, "E": 4.25, "C": 8.33, "Y": 10.07,
    "H": 6.04, "K": 10.54, "R": 12.48,
}


def validate_sequence(sequence: str) -> str:
    """Clean and validate a one-letter amino-acid sequence."""
    if not isinstance(sequence, str):
        raise ValueError("Sequence must be text")
    cleaned = "".join(sequence.split()).upper()
    if not cleaned:
        raise ValueError("Sequence is empty")
    invalid = sorted(set(cleaned) - STANDARD_AMINO_ACIDS)
    if invalid:
        raise ValueError(
            "Invalid amino acid characters: " + ", ".join(invalid)
            + ". Allowed characters: " + "".join(sorted(STANDARD_AMINO_ACIDS))
        )
    return cleaned


def sequence_composition(sequence: str) -> dict:
    sequence = validate_sequence(sequence)
    length = len(sequence)
    counts = {aa: sequence.count(aa) for aa in ("P", "T", "S")}
    percentages = {f"{aa}_percent": 100.0 * counts[aa] / length for aa in counts}
    return {
        "length": length,
        "P_count": counts["P"],
        "T_count": counts["T"],
        "S_count": counts["S"],
        "PTS_count": sum(counts.values()),
        "P_percent": percentages["P_percent"],
        "T_percent": percentages["T_percent"],
        "S_percent": percentages["S_percent"],
        "PTS_percent": 100.0 * sum(counts.values()) / length,
    }


def calculate_sequence_metrics(sequence: str) -> dict:
    sequence = validate_sequence(sequence)
    molecular_weight = (
        sum(AMINO_ACID_MASSES[aa] for aa in sequence) + 18.01528
    )
    extinction = sum(
        {"W": 5500, "Y": 1490, "C": 125}.get(aa, 0)
        for aa in sequence
    )
    return {
        "sequence": sequence,
        "length": len(sequence),
        "molecular_weight_da": molecular_weight,
        "molecular_weight_kda": molecular_weight / 1000.0,
        "extinction_coefficient": extinction,
        "epsilon280": extinction,
        **sequence_composition(sequence),
        "net_charge": estimate_net_charge(sequence),
    }


def estimate_net_charge(sequence: str, pH: float = 7.4) -> float:
    sequence = validate_sequence(sequence)

    def fraction(pka: float, acidic: bool) -> float:
        # acidic: deprotonated fraction; basic: protonated fraction
        import math
        ratio = 10 ** (pH - pka)
        return ratio / (1 + ratio) if acidic else 1 / (1 + ratio)

    positive = fraction(PKA["NTERM"], False) + sum(
        sequence.count(aa) * fraction(PKA[aa], False) for aa in ("K", "R", "H")
    )
    negative = fraction(PKA["CTERM"], True) + sum(
        sequence.count(aa) * fraction(PKA[aa], True) for aa in ("D", "E", "C", "Y")
    )
    return positive - negative


def calculate_net_charge(sequence: str, pH: float = 7.4) -> float:
    return estimate_net_charge(sequence, pH)


def generate_mutants(
    base_sequence: str,
    substitutions: Optional[Iterable[tuple[str, str]]] = None,
    fractions: Optional[Iterable[float]] = None,
) -> list[dict]:
    """Generate systematic substitutions and PTS-length truncations."""
    base_sequence = validate_sequence(base_sequence)
    mutants: list[dict] = [{
        "name": "base",
        "sequence": base_sequence,
        **calculate_sequence_metrics(base_sequence),
    }]

    # substitutions are pairs: (from_residue, to_residue)
    for from_aa, to_aa in substitutions or []:
        from_aa, to_aa = from_aa.upper(), to_aa.upper()
        if from_aa not in STANDARD_AMINO_ACIDS or to_aa not in STANDARD_AMINO_ACIDS:
            raise ValueError("Substitution residues must be standard amino acids")
        count = base_sequence.count(from_aa)
        seq = base_sequence.replace(from_aa, to_aa)
        mutants.append({
            "name": f"{from_aa}->{to_aa} ({count} positions)",
            "sequence": seq,
            **calculate_sequence_metrics(seq),
        })

    for fraction in fractions or []:
        if not 0 < fraction <= 1:
            raise ValueError("Length fractions must be greater than 0 and at most 1")
        length = max(1, round(len(base_sequence) * fraction))
        seq = base_sequence[:length]
        mutants.append({
            "name": f"trunc-{int(fraction * 100)}%",
            "sequence": seq,
            **calculate_sequence_metrics(seq),
        })
    return mutants


def generate_mutant_series(
    base_sequence: str,
    substitutions: Optional[Iterable[tuple[str, str]]] = None,
    fractions: Optional[Iterable[float]] = None,
) -> list[dict]:
    return generate_mutants(base_sequence, substitutions, fractions)


def construct_metrics(sequence: str) -> dict:
    return calculate_sequence_metrics(sequence)


clean_sequence = validate_sequence
calculate_molecular_weight = lambda sequence: calculate_sequence_metrics(sequence)["molecular_weight_da"]
calculate_extinction_coefficient = lambda sequence: calculate_sequence_metrics(sequence)["extinction_coefficient"]
amino_acid_composition = sequence_composition
