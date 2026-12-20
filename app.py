"""Flask application for PTS-FRET Studio."""

from __future__ import annotations

import csv
import base64
import io
import json
import re
import zipfile
from pathlib import Path

import matplotlib

import numpy as np
from openpyxl import load_workbook
from openpyxl.utils.exceptions import InvalidFileException

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from flask import (
    Flask,
    Response,
    redirect,
    render_template,
    request,
    send_file,
    session,
    url_for,
)

from design import (
    SCAFFOLDS,
    apply_scaffold,
    calculate_sequence_metrics,
    generate_mutant_series,
    validate_sequence,
)
from labeling import (
    DYE_PRESETS,
    calculate_dol,
    calculate_protein_concentration,
    plan_reaction,
)
from smfret import (
    calculate_ideal_distance,
    fit_histogram_peak,
    gaussian,
    parse_distance_txt,
    parse_histogram_txt,
)


app = Flask(__name__)
app.secret_key = "pts-fret-studio-local-development-key"

BASE_DIR = Path(__file__).resolve().parent
SAMPLE_CSV = BASE_DIR / "sample_data" / "sample_smfret.csv"
SAMPLE_HISTOGRAM = BASE_DIR / "sample_data" / "sample_smfret_histogram.txt"
SAMPLE_DISTANCE = BASE_DIR / "sample_data" / "sample_smfret_Dist.txt"


def _float(value, default):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def read_construct_excel(uploaded_file):
    """Read construct names and validated PTS sequences from the first worksheet."""
    try:
        workbook = load_workbook(uploaded_file, read_only=True, data_only=True)
    except (InvalidFileException, OSError, ValueError, zipfile.BadZipFile) as exc:
        raise ValueError(
            "Could not read the Excel file. Please upload a valid .xlsx workbook."
        ) from exc

    worksheet = workbook.active
    rows = worksheet.iter_rows(values_only=True)
    headers = next(rows, None)
    if not headers:
        workbook.close()
        raise ValueError("The Excel worksheet is empty.")

    normalized_headers = {
        re.sub(r"[^a-z0-9]", "", str(value).strip().lower()): index
        for index, value in enumerate(headers)
        if value is not None
    }
    name_index = next(
        (normalized_headers[key] for key in ("constructname", "construct", "name")
         if key in normalized_headers),
        None,
    )
    sequence_index = next(
        (normalized_headers[key] for key in ("ptssequence", "sequence", "pts")
         if key in normalized_headers),
        None,
    )
    if name_index is None or sequence_index is None:
        workbook.close()
        raise ValueError(
            "Excel columns must include construct name and PTS sequence "
            "(for example, 'construct_name' and 'pts_sequence')."
        )

    constructs = []
    try:
        for row_number, row in enumerate(rows, start=2):
            name_value = row[name_index] if name_index < len(row) else None
            sequence_value = row[sequence_index] if sequence_index < len(row) else None
            if name_value is None and sequence_value is None:
                continue
            name = str(name_value).strip() if name_value is not None else ""
            if not name:
                name = f"Construct row {row_number}"
            try:
                sequence = validate_sequence(sequence_value)
            except ValueError as exc:
                raise ValueError(f"Excel row {row_number} ({name}): {exc}") from exc
            constructs.append({"name": name, "sequence": sequence})
    finally:
        workbook.close()

    if not constructs:
        raise ValueError("The Excel worksheet contains no construct sequences.")
    return constructs


@app.get("/")
@app.get("/design")
def design():
    handed_off = session.get("design_handoff")
    sequence = handed_off.get("sequence", "") if handed_off else request.args.get("sequence", "")
    construct_name = handed_off.get("name", "PTS construct") if handed_off else request.args.get("name", "PTS construct")
    form = {
        "sequence": sequence,
        "construct_name": construct_name,
        "mutant_from": "",
        "mutant_to": "",
        "fraction": "0.5",
        "scaffold": "none",
    }
    return render_template(
        "design.html",
        form=form,
        scaffolds=SCAFFOLDS,
        metrics=None,
        constructs=[],
        mutants=[],
        error=None,
    )


@app.post("/design/calculate")
def calculate_design():
    form = {
        "sequence": request.form.get("sequence", ""),
        "construct_name": request.form.get("construct_name", "PTS construct"),
        "mutant_from": request.form.get("mutant_from", "").upper(),
        "mutant_to": request.form.get("mutant_to", "").upper(),
        "fraction": request.form.get("fraction", ""),
        "scaffold": request.form.get("scaffold", "none"),
    }
    try:
        if form["scaffold"] not in SCAFFOLDS:
            raise ValueError("Select a valid scaffold option")
        sources = []
        if form["sequence"].strip():
            sources.append({
                "name": form["construct_name"].strip() or "PTS construct",
                "sequence": validate_sequence(form["sequence"]),
            })

        excel_file = request.files.get("excel_file")
        if excel_file and excel_file.filename:
            if Path(excel_file.filename).suffix.lower() != ".xlsx":
                raise ValueError("Please upload an .xlsx Excel file.")
            sources.extend(read_construct_excel(excel_file))
        if not sources:
            raise ValueError("Enter a PTS sequence or upload an Excel file.")

        mutations = []
        if form["mutant_from"] or form["mutant_to"]:
            if not form["mutant_from"] or not form["mutant_to"]:
                raise ValueError("Enter both a residue to replace and a replacement residue")
            mutations.append((form["mutant_from"], form["mutant_to"]))
        fractions = []
        if form["fraction"].strip():
            fractions.append(float(form["fraction"]))
        constructs = []
        mutants = []
        for source in sources:
            source_metrics = calculate_sequence_metrics(
                apply_scaffold(source["sequence"], form["scaffold"])
            )
            source_metrics["name"] = source["name"]
            constructs.append(source_metrics)
            for mutant in generate_mutant_series(
                source["sequence"],
                substitutions=mutations,
                fractions=fractions,
            ):
                mutant_sequence = apply_scaffold(mutant["sequence"], form["scaffold"])
                mutants.append({
                    **calculate_sequence_metrics(mutant_sequence),
                    "name": f"{source['name']} - {mutant['name']}",
                })
        return render_template(
            "design.html",
            form=form,
            scaffolds=SCAFFOLDS,
            metrics=constructs[0],
            constructs=constructs,
            mutants=mutants,
            error=None,
        )
    except (ValueError, TypeError) as exc:
        return render_template(
            "design.html",
            form=form,
            scaffolds=SCAFFOLDS,
            metrics=None,
            constructs=[],
            mutants=[],
            error=str(exc),
        )


@app.post("/design/example")
@app.get("/design/example")
def design_example():
    sequence = "PTTPSTTPSTTPTSPTTPSTTPTSPTSTP"
    form = {
        "sequence": sequence,
        "construct_name": "PTS-example",
        "mutant_from": "P",
        "mutant_to": "A",
        "fraction": "0.5",
        "scaffold": "none",
    }
    metrics = calculate_sequence_metrics(sequence)
    metrics["name"] = form["construct_name"]
    return render_template(
        "design.html",
        form=form,
        scaffolds=SCAFFOLDS,
        metrics=metrics,
        constructs=[metrics],
        mutants=[],
        error=None,
    )


@app.post("/design/send")
def send_to_labeling():
    sequence = request.form.get("final_sequence", request.form.get("sequence", ""))
    name = request.form.get("construct_name", "PTS construct")
    try:
        metrics = calculate_sequence_metrics(sequence)
        session["labeling_handoff"] = {
            "name": name,
            "sequence": metrics["sequence"],
            "epsilon280": metrics["epsilon280"],
            "molecular_weight_da": metrics["molecular_weight_da"],
        }
    except ValueError:
        session["labeling_handoff"] = {"name": name, "sequence": sequence, "epsilon280": 0, "molecular_weight_da": 0}
    return redirect(url_for("labeling"))


@app.post("/design/download-csv")
def download_design_csv():
    sequence = request.form.get("final_sequence", request.form.get("sequence", ""))
    metrics = calculate_sequence_metrics(sequence)
    output = io.StringIO()
    writer = csv.writer(output)
    writer.writerow(["name", "length", "P_count", "T_count", "S_count", "net_charge", "molecular_weight_da", "epsilon280"])
    writer.writerow([
        request.form.get("construct_name", "PTS construct"),
        metrics["length"],
        metrics["P_count"],
        metrics["T_count"],
        metrics["S_count"],
        metrics["net_charge"],
        metrics["molecular_weight_da"],
        metrics["epsilon280"],
    ])
    return Response(
        output.getvalue(),
        mimetype="text/csv",
        headers={"Content-Disposition": "attachment; filename=construct.csv"},
    )


@app.post("/design/download-fasta")
def download_design_fasta():
    name = request.form.get("construct_name", "PTS construct")
    sequence = calculate_sequence_metrics(
        request.form.get("final_sequence", request.form.get("sequence", ""))
    )["sequence"]
    text = f">{name}\n{sequence}\n"
    return Response(
        text,
        mimetype="text/plain",
        headers={"Content-Disposition": "attachment; filename=construct.fasta"},
    )


@app.route("/labeling", methods=["GET", "POST"])
def labeling():
    handoff = session.get("labeling_handoff", {})
    defaults = {
        "construct_name": handoff.get("name", "PTS-example"),
        "stock_a280": "",
        "stock_protein_epsilon": str(handoff.get("epsilon280") or 50000),
        "stock_path_length": "1.0",
        "molecular_weight_da": (
            f"{float(handoff['molecular_weight_da']):.2f}"
            if handoff.get("molecular_weight_da")
            else ""
        ),
        "protein_um": "100",
        "volume_ul": "100",
        "dye_mm": "10",
        "target_ratio": "5",
        "dye_preset": "Alexa Fluor 488",
        "a280": "",
        "adye": "",
        "protein_epsilon": str(handoff.get("epsilon280") or 50000),
        "dye_epsilon": str(DYE_PRESETS["Alexa Fluor 488"]["epsilon_dye"]),
        "cf280": str(DYE_PRESETS["Alexa Fluor 488"]["cf280"]),
        "path_length": "1.0",
    }
    state = session.get("labeling_calculations", {})
    values = {**defaults, **state.get("values", {})}
    results = state.get("results", {})
    errors = state.get("errors", {})

    if request.method == "POST":
        action_fields = {
            "stock": (
                "stock_a280",
                "stock_protein_epsilon",
                "stock_path_length",
                "molecular_weight_da",
            ),
            "reaction": ("protein_um", "volume_ul", "dye_mm", "target_ratio"),
            "dol": (
                "dye_preset",
                "a280",
                "adye",
                "protein_epsilon",
                "dye_epsilon",
                "cf280",
                "path_length",
            ),
        }
        action = request.form.get("action")
        if action not in action_fields:
            errors["page"] = "Select a valid labeling calculation."
        else:
            for field in action_fields[action]:
                if field in request.form:
                    values[field] = request.form[field]
            errors.pop("page", None)
            errors.pop(action, None)
            try:
                if action == "stock":
                    molecular_weight = (
                        _required_float(values["molecular_weight_da"], "Molecular weight")
                        if values["molecular_weight_da"].strip()
                        else None
                    )
                    results["stock"] = calculate_protein_concentration(
                        _required_float(values["stock_a280"], "A280"),
                        _required_float(
                            values["stock_protein_epsilon"],
                            "Protein extinction coefficient",
                        ),
                        _required_float(values["stock_path_length"], "Path length"),
                        molecular_weight,
                    )
                elif action == "reaction":
                    results["reaction"] = plan_reaction(
                        _required_float(values["protein_um"], "Protein stock concentration"),
                        _required_float(values["volume_ul"], "Target volume"),
                        _required_float(values["dye_mm"], "Dye stock concentration"),
                        _required_float(values["target_ratio"], "Molar ratio"),
                    )
                else:
                    preset_name = values["dye_preset"]
                    if preset_name not in DYE_PRESETS:
                        raise ValueError("Select a valid dye preset.")
                    if preset_name != "Custom Dye":
                        preset = DYE_PRESETS[preset_name]
                        values["dye_epsilon"] = str(preset["epsilon_dye"])
                        values["cf280"] = str(preset["cf280"])
                    results["dol"] = calculate_dol(
                        _required_float(values["a280"], "A280"),
                        _required_float(values["adye"], "Dye absorbance"),
                        _required_float(
                            values["protein_epsilon"],
                            "Protein extinction coefficient",
                        ),
                        _required_float(values["dye_epsilon"], "Dye extinction coefficient"),
                        _required_float(values["cf280"], "CF280"),
                        _required_float(values["path_length"], "Path length"),
                    )
            except (ValueError, TypeError) as exc:
                results.pop(action, None)
                errors[action] = str(exc)
            else:
                errors.pop(action, None)

        session["labeling_calculations"] = {
            "values": values,
            "results": results,
            "errors": errors,
        }

    selected_preset = DYE_PRESETS.get(values["dye_preset"], DYE_PRESETS["Alexa Fluor 488"])
    dye_absorbance_wavelength = selected_preset["peak_wavelength_nm"] or None
    return render_template(
        "labeling.html",
        form=values,
        presets=DYE_PRESETS,
        dye_absorbance_wavelength=dye_absorbance_wavelength,
        stock_result=results.get("stock"),
        protocol=results.get("reaction"),
        dol=results.get("dol"),
        stock_error=errors.get("stock"),
        reaction_error=errors.get("reaction"),
        dol_error=errors.get("dol"),
        error=errors.get("page"),
    )


@app.post("/labeling/example")
def labeling_example():
    values = {
        "construct_name": session.get("labeling_handoff", {}).get("name", "PTS-example"),
        "stock_a280": "0.50",
        "stock_protein_epsilon": "50000",
        "stock_path_length": "1.0",
        "molecular_weight_da": "50000",
        "protein_um": "100",
        "volume_ul": "100",
        "dye_mm": "10",
        "target_ratio": "5",
        "dye_preset": "Alexa Fluor 488",
        "a280": "0.50",
        "adye": "0.20",
        "protein_epsilon": "50000",
        "dye_epsilon": "73000",
        "cf280": "0.11",
        "path_length": "1.0",
    }
    session["labeling_calculations"] = {
        "values": values,
        "results": {
            "stock": calculate_protein_concentration(0.5, 50000, 1, 50000),
            "reaction": plan_reaction(100, 100, 10, 5),
            "dol": calculate_dol(0.5, 0.2, 50000, 73000, 0.11, 1),
        },
        "errors": {},
    }
    return redirect(url_for("labeling"))


def _required_float(value, label):
    try:
        return float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be a number.") from exc


@app.post("/labeling/send")
def send_to_smfret():
    session["smfret_handoff"] = {
        "name": request.form.get("construct_name", "PTS-example"),
        "sequence_length": "100",
        "r0": "5.4",
    }
    return redirect(url_for("smfret"))


@app.post("/labeling/download")
def download_labeling_csv():
    output = io.StringIO()
    writer = csv.writer(output)
    writer.writerow(["construct", "protein_volume_ul", "dye_volume_ul", "buffer_volume_ul", "dmso_percent", "DOL_percent", "status"])
    writer.writerow([
        request.form.get("construct_name", "PTS construct"),
        request.form.get("protein_volume_ul", ""),
        request.form.get("dye_volume_ul", ""),
        request.form.get("buffer_volume_ul", ""),
        request.form.get("dmso_percent", ""),
        request.form.get("dol_percent", ""),
        request.form.get("status", ""),
    ])
    return Response(output.getvalue(), mimetype="text/csv", headers={"Content-Disposition": "attachment; filename=labeling.csv"})


def _figure_data_uri(figure):
    output = io.BytesIO()
    figure.savefig(output, format="png", dpi=120)
    plt.close(figure)
    return "data:image/png;base64," + base64.b64encode(output.getvalue()).decode("ascii")


def _histogram_figure(histogram_rows, results, gaussian_fit):
    centers = [row["bin_center"] for row in histogram_rows]
    counts = [row["burst_count"] for row in histogram_rows]
    widths = [row["bin_width"] for row in histogram_rows]
    figure, axis = plt.subplots(figsize=(8, 4))
    axis.bar(centers, counts, width=widths, align="center", color="#6baed6", edgecolor="white")
    marked_means = sorted({
        row["mean_E"] for row in results if row.get("mean_E") is not None
    })
    for index, mean_e in enumerate(marked_means):
        axis.axvline(
            mean_e,
            color="#d62728",
            linestyle="--",
            label="Mean E" if index == 0 else None,
        )
    if gaussian_fit and gaussian_fit.get("fit_available"):
        x_values = np.linspace(min(centers), max(centers), 300)
        axis.plot(
            x_values,
            gaussian(x_values, gaussian_fit["mean"], gaussian_fit["sigma"], gaussian_fit["amplitude"]),
            color="#17324d",
            linewidth=2,
            label="Gaussian fit",
        )
    axis.set_xlabel("FRET Efficiency")
    axis.set_ylabel("Bursts")
    axis.set_title("FRET Histogram")
    if marked_means or (gaussian_fit and gaussian_fit.get("fit_available")):
        axis.legend()
    axis.grid(axis="y", alpha=0.2)
    figure.tight_layout()
    return figure


def _distance_figure(results):
    figure, axis = plt.subplots(figsize=(8, 4))
    positions = np.arange(len(results), dtype=float)
    offset = 0.18
    calculated = [row["calculated_distance_nm"] for row in results]
    errors = [row["error_nm"] for row in results]
    ideal = [row["ideal_distance_nm"] for row in results]
    axis.errorbar(
        positions - offset,
        calculated,
        yerr=errors,
        fmt="o",
        capsize=5,
        color="#2563eb",
        label="Calculated distance",
    )
    axis.scatter(positions + offset, ideal, marker="D", color="#e67e22", label="Ideal static Förster distance")
    axis.set_xticks(positions, [row["sample_name"] for row in results], rotation=20, ha="right")
    axis.set_ylabel("Distance (nm)")
    axis.set_title("Calculated and Ideal Distance Comparison")
    axis.legend()
    axis.grid(axis="y", alpha=0.2)
    figure.tight_layout()
    return figure


def _smfret_page(histogram_rows=None, results=None, gaussian_fit=None, r0="5.4", error=None):
    histogram_rows = histogram_rows or []
    results = results or []
    histogram_plot_url = None
    distance_plot_url = None
    if histogram_rows and results:
        histogram_plot_url = _figure_data_uri(
            _histogram_figure(histogram_rows, results, gaussian_fit)
        )
        distance_plot_url = _figure_data_uri(_distance_figure(results))
    return render_template(
        "smfret.html",
        construct_name=session.get("smfret_handoff", {}).get("name", "PTS sample"),
        r0=r0,
        histogram_rows=histogram_rows,
        results=results,
        histogram_plot_url=histogram_plot_url,
        distance_plot_url=distance_plot_url,
        histogram_json=json.dumps(histogram_rows),
        results_json=json.dumps(results),
        error=error,
    )


@app.route("/smfret", methods=["GET", "POST"])
def smfret():
    handoff = session.get("smfret_handoff", {})
    r0 = request.form.get("r0", handoff.get("r0", "5.4"))
    histogram_rows = []
    results = []
    gaussian_fit = None
    error = None

    try:
        if request.method == "POST":
            r0_value = _required_float(r0, "Förster radius R0")
            if r0_value <= 0:
                raise ValueError("Förster radius R0 must be positive.")
            histogram_file = request.files.get("histogram_file")
            if not histogram_file or not histogram_file.filename:
                raise ValueError("Upload a FRET histogram .txt file.")
            if Path(histogram_file.filename).suffix.lower() != ".txt":
                raise ValueError("FRET histogram must be a .txt file.")
            histogram_rows = parse_histogram_txt(histogram_file.stream)
            gaussian_fit = fit_histogram_peak(histogram_rows)

            distance_mode = request.form.get("distance_mode", "upload")
            if distance_mode == "upload":
                distance_file = request.files.get("distance_file")
                if not distance_file or not distance_file.filename:
                    raise ValueError("Upload a calculated distance .txt file.")
                if Path(distance_file.filename).suffix.lower() != ".txt":
                    raise ValueError("Calculated distance data must be a .txt file.")
                distance_rows = parse_distance_txt(distance_file.stream)
            elif distance_mode == "manual":
                sample_name = request.form.get("sample_name", "").strip()
                if not sample_name:
                    raise ValueError("Enter a sample name for the manual distance.")
                mean_e_text = request.form.get("mean_E", "").strip()
                try:
                    mean_e = float(mean_e_text) if mean_e_text else None
                    distance_nm = float(request.form.get("calculated_distance_nm", ""))
                    error_nm = float(request.form.get("error_nm", ""))
                except ValueError as exc:
                    raise ValueError("Manual distance and error must be numeric; mean E is optional.") from exc
                if not np.isfinite(distance_nm) or distance_nm <= 0:
                    raise ValueError("Calculated distance must be a positive finite number.")
                if not np.isfinite(error_nm) or error_nm < 0:
                    raise ValueError("Distance error must be a non-negative finite number.")
                distance_rows = [{
                    "sample_name": sample_name,
                    "mean_E": mean_e,
                    "calculated_distance_nm": distance_nm,
                    "error_nm": error_nm,
                }]
            else:
                raise ValueError("Choose upload or manual distance entry.")

            for distance_row in distance_rows:
                mean_e = (
                    distance_row["mean_E"]
                    if distance_row["mean_E"] is not None
                    else gaussian_fit["mean"]
                )
                ideal_distance = calculate_ideal_distance(mean_e, r0_value)
                results.append({
                    **distance_row,
                    "mean_E": mean_e,
                    "ideal_distance_nm": ideal_distance,
                    "R0_nm": r0_value,
                })
        elif request.args.get("example") == "1":
            r0_value = float(r0)
            histogram_rows = parse_histogram_txt(SAMPLE_HISTOGRAM)
            gaussian_fit = fit_histogram_peak(histogram_rows)
            distance_rows = parse_distance_txt(SAMPLE_DISTANCE)
            for distance_row in distance_rows:
                mean_e = (
                    distance_row["mean_E"]
                    if distance_row["mean_E"] is not None
                    else gaussian_fit["mean"]
                )
                results.append({
                    **distance_row,
                    "mean_E": mean_e,
                    "ideal_distance_nm": calculate_ideal_distance(mean_e, r0_value),
                    "R0_nm": r0_value,
                })
    except (ValueError, UnicodeDecodeError, OSError) as exc:
        error = str(exc)
        histogram_rows = []
        results = []
        gaussian_fit = None

    return _smfret_page(histogram_rows, results, gaussian_fit, r0, error)


@app.post("/smfret/example")
def smfret_example():
    return redirect(url_for("smfret", example="1"))


@app.post("/smfret/download")
def download_smfret_csv():
    try:
        results = json.loads(request.form.get("results_json", "[]"))
    except json.JSONDecodeError as exc:
        raise ValueError("Invalid smFRET result data for CSV download.") from exc
    output = io.StringIO()
    writer = csv.writer(output)
    writer.writerow([
        "sample_name",
        "ideal_distance_nm",
        "calculated_distance_nm",
        "error_nm",
        "mean_E",
        "R0_nm",
    ])
    for row in results:
        writer.writerow([
            row["sample_name"],
            row["ideal_distance_nm"],
            row["calculated_distance_nm"],
            row["error_nm"],
            row["mean_E"],
            row["R0_nm"],
        ])
    return Response(output.getvalue(), mimetype="text/csv", headers={"Content-Disposition": "attachment; filename=smfret_results.csv"})


@app.post("/smfret/download-plot")
def download_smfret_plot():
    try:
        histogram_rows = json.loads(request.form.get("histogram_json", "[]"))
        results = json.loads(request.form.get("results_json", "[]"))
    except json.JSONDecodeError as exc:
        raise ValueError("Invalid smFRET plot data.") from exc
    if not histogram_rows or not results:
        raise ValueError("Histogram and distance results are required to create the plot.")
    gaussian_fit = fit_histogram_peak(histogram_rows)
    figure, (histogram_axis, distance_axis) = plt.subplots(2, 1, figsize=(9, 8))
    centers = [row["bin_center"] for row in histogram_rows]
    counts = [row["burst_count"] for row in histogram_rows]
    widths = [row["bin_width"] for row in histogram_rows]
    histogram_axis.bar(centers, counts, width=widths, align="center", color="#6baed6", edgecolor="white")
    for index, mean_e in enumerate(sorted({row["mean_E"] for row in results})):
        histogram_axis.axvline(mean_e, color="#d62728", linestyle="--", label="Mean E" if index == 0 else None)
    if gaussian_fit["fit_available"]:
        x_values = np.linspace(min(centers), max(centers), 300)
        histogram_axis.plot(
            x_values,
            gaussian(x_values, gaussian_fit["mean"], gaussian_fit["sigma"], gaussian_fit["amplitude"]),
            color="#17324d",
            label="Gaussian fit",
        )
    histogram_axis.set_xlabel("FRET Efficiency")
    histogram_axis.set_ylabel("Bursts")
    histogram_axis.set_title("FRET Histogram")
    if gaussian_fit["fit_available"] or results:
        histogram_axis.legend()
    positions = np.arange(len(results), dtype=float)
    distance_axis.errorbar(
        positions - 0.18,
        [row["calculated_distance_nm"] for row in results],
        yerr=[row["error_nm"] for row in results],
        fmt="o",
        capsize=5,
        label="Calculated distance",
    )
    distance_axis.scatter(
        positions + 0.18,
        [row["ideal_distance_nm"] for row in results],
        marker="D",
        label="Ideal static Förster distance",
    )
    distance_axis.set_xticks(positions, [row["sample_name"] for row in results], rotation=20, ha="right")
    distance_axis.set_ylabel("Distance (nm)")
    distance_axis.set_title("Calculated and Ideal Distance Comparison")
    distance_axis.legend()
    figure.tight_layout()
    output = io.BytesIO()
    figure.savefig(output, format="png", dpi=150)
    plt.close(figure)
    output.seek(0)
    return send_file(output, mimetype="image/png", as_attachment=True, download_name="smfret_plot.png")


if __name__ == "__main__":
    app.run(debug=True)
