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
from openpyxl import Workbook

import numpy as np
from openpyxl import load_workbook
from openpyxl.utils.exceptions import InvalidFileException

matplotlib.use("Agg")
import matplotlib.pyplot as plt
matplotlib.rcParams["svg.fonttype"] = "none"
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
    normalize_dol_result,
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
SAMPLE_HISTOGRAM_UNGLYCOSYLATED = BASE_DIR / "sample_data" / "sample_smfret_unglycosylated_histogram.txt"
SAMPLE_DISTANCE_UNGLYCOSYLATED = BASE_DIR / "sample_data" / "sample_smfret_unglycosylated_Dist.txt"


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
        "motifs": "",
        "cysteine_state": "reduced",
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
        "motifs": request.form.get("motifs", ""),
        "cysteine_state": request.form.get("cysteine_state", "reduced"),
    }
    try:
        if form["scaffold"] not in SCAFFOLDS:
            raise ValueError("Select a valid scaffold option")
        if form["cysteine_state"] not in {"reduced", "oxidized"}:
            raise ValueError("Select reduced or oxidized cysteine state")
        motifs = [motif.strip() for motif in form["motifs"].split(",") if motif.strip()]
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
                apply_scaffold(source["sequence"], form["scaffold"]),
                motifs=motifs,
                cysteine_state=form["cysteine_state"],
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
                    **calculate_sequence_metrics(
                        mutant_sequence,
                        motifs=motifs,
                        cysteine_state=form["cysteine_state"],
                    ),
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
        "motifs": "",
        "cysteine_state": "reduced",
    }
    metrics = calculate_sequence_metrics(sequence, cysteine_state=form["cysteine_state"])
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
        molecular_weight = request.form.get("molecular_weight_da")
        epsilon280 = request.form.get("epsilon280")
        if molecular_weight:
            molecular_weight = round(float(molecular_weight), 2)
        else:
            molecular_weight = round(metrics["molecular_weight_da"], 2)
        if epsilon280:
            epsilon280 = float(epsilon280)
        else:
            epsilon280 = metrics["epsilon280"]
        session["labeling_handoff"] = {
            "name": name,
            "sequence": metrics["sequence"],
            "epsilon280": epsilon280,
            "molecular_weight_da": molecular_weight,
        }
    except (ValueError, TypeError):
        session["labeling_handoff"] = {"name": name, "sequence": sequence, "epsilon280": 0, "molecular_weight_da": 0}
    return redirect(url_for("labeling"))


@app.get("/design/download-template")
def download_design_template():
    workbook = Workbook()
    worksheet = workbook.active
    worksheet.title = "Constructs"
    worksheet.append(["name", "sequence"])
    worksheet.append(["PTS-example-1", "PTSPTSPT"])
    worksheet.append(["PTS-example-2", "TSPTPTSP"])
    output = io.BytesIO()
    workbook.save(output)
    output.seek(0)
    return send_file(
        output,
        mimetype="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        as_attachment=True,
        download_name="pts_construct_template.xlsx",
    )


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
        "number_of_sites": "1",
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
            "use_stock": ("stock_concentration_um",),
            "reaction": ("protein_um", "volume_ul", "dye_mm", "target_ratio"),
            "dol": (
                "construct_name",
                "dye_preset",
                "a280",
                "adye",
                "protein_epsilon",
                "dye_epsilon",
                "cf280",
                "path_length",
                "number_of_sites",
            ),
            "add_to_batch": (
                "construct_name",
                "dye_preset",
                "a280",
                "adye",
                "protein_epsilon",
                "dye_epsilon",
                "cf280",
                "path_length",
                "number_of_sites",
            ),
        }
        action = request.form.get("action")
        if action not in action_fields:
            errors["page"] = "Select a valid labeling calculation."
        else:
            for field in action_fields[action]:
                if field in request.form:
                    values[field] = request.form[field]
            error_key = "dol" if action == "add_to_batch" else action
            errors.pop("page", None)
            errors.pop(error_key, None)
            try:
                if action == "use_stock":
                    stock_concentration = _required_float(
                        values["stock_concentration_um"],
                        "Stock protein concentration",
                    )
                    if stock_concentration <= 0:
                        raise ValueError("Stock protein concentration must be positive.")
                    values["protein_um"] = f"{stock_concentration:.2f}"
                elif action == "stock":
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
                    dol_result = calculate_dol(
                        _required_float(values["a280"], "A280"),
                        _required_float(values["adye"], "Dye absorbance"),
                        _required_float(
                            values["protein_epsilon"],
                            "Protein extinction coefficient",
                        ),
                        _required_float(values["dye_epsilon"], "Dye extinction coefficient"),
                        _required_float(values["cf280"], "CF280"),
                        _required_float(values["path_length"], "Path length"),
                        int(values["number_of_sites"]),
                    )
                    results["dol"] = dol_result
                    if action == "add_to_batch":
                        batch = session.get("labeling_batch", [])
                        batch.append(normalize_dol_result({
                            "sample_name": values["construct_name"] or "Labeled sample",
                            "dye": values["dye_preset"],
                            "number_of_sites": dol_result["number_of_sites"],
                            "protein_concentration_um": dol_result["protein_concentration_um"],
                            "dye_concentration_um": dol_result["dye_concentration_um"],
                            "protein_dye_ratio": dol_result["protein_dye_ratio"],
                            "dol_percent": dol_result["dol_percent"],
                            "status": dol_result["status"],
                            "target_dol_percent": dol_result["target_dol_percent"],
                            "lower_optimal_dol_percent": dol_result["lower_optimal_dol_percent"],
                            "upper_optimal_dol_percent": dol_result["upper_optimal_dol_percent"],
                        }))
                        session["labeling_batch"] = batch
            except (ValueError, TypeError) as exc:
                if action != "use_stock":
                    results.pop(error_key, None)
                errors[error_key] = str(exc)
            else:
                errors.pop(error_key, None)

        session["labeling_calculations"] = {
            "values": values,
            "results": results,
            "errors": errors,
        }

    dol_result = normalize_dol_result(results.get("dol"))
    if dol_result is not None:
        results["dol"] = dol_result
        session["labeling_calculations"] = {
            "values": values,
            "results": results,
            "errors": errors,
        }
    batch = [
        normalize_dol_result(row)
        for row in session.get("labeling_batch", [])
    ]
    if batch:
        session["labeling_batch"] = batch

    selected_preset = DYE_PRESETS.get(values["dye_preset"], DYE_PRESETS["Alexa Fluor 488"])
    dye_absorbance_wavelength = selected_preset["peak_wavelength_nm"] or None
    return render_template(
        "labeling.html",
        form=values,
        presets=DYE_PRESETS,
        dye_absorbance_wavelength=dye_absorbance_wavelength,
        stock_result=results.get("stock"),
        protocol=results.get("reaction"),
        dol=dol_result,
        batch=batch,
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
        "number_of_sites": "1",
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


@app.post("/labeling/download-batch")
def download_labeling_batch_csv():
    output = io.StringIO()
    writer = csv.writer(output)
    writer.writerow([
        "sample_name",
        "dye",
        "number_of_sites",
        "protein_concentration_um",
        "dye_concentration_um",
        "protein_dye_ratio",
        "DOL_percent",
        "status",
    ])
    for row in session.get("labeling_batch", []):
        writer.writerow([
            row["sample_name"],
            row["dye"],
            row["number_of_sites"],
            row["protein_concentration_um"],
            row["dye_concentration_um"],
            row["protein_dye_ratio"],
            row["dol_percent"],
            row["status"],
        ])
    return Response(
        output.getvalue(),
        mimetype="text/csv",
        headers={"Content-Disposition": "attachment; filename=labeling_batch.csv"},
    )


def _figure_data_uri(figure):
    output = io.BytesIO()
    figure.savefig(output, format="png", dpi=120)
    plt.close(figure)
    return "data:image/png;base64," + base64.b64encode(output.getvalue()).decode("ascii")


def _draw_histogram(axis, histograms, results, include_gaussian=False):
    colors = plt.get_cmap("tab10")
    for index, histogram in enumerate(histograms):
        rows = histogram["rows"]
        centers = np.asarray([row["bin_center"] for row in rows], dtype=float)
        counts = np.asarray([row["burst_count"] for row in rows], dtype=float)
        widths = [row["bin_width"] for row in rows]
        total = float(np.sum(counts))
        if total <= 0:
            continue
        color = colors(index % 10)
        axis.bar(
            centers,
            counts / total,
            width=widths,
            align="center",
            alpha=0.38,
            edgecolor=color,
            color=color,
            label=histogram["sample_name"],
        )
        fit = histogram["fit"]
        if include_gaussian and fit.get("fit_available"):
            x_values = np.linspace(float(np.min(centers)), float(np.max(centers)), 300)
            axis.plot(
                x_values,
                gaussian(x_values, fit["mean"], fit["sigma"], fit["amplitude"] / total),
                color=color,
                linewidth=2,
                linestyle="-",
            )

    for index, row in enumerate(results):
        axis.axvline(
            row["mean_E"],
            color=colors(index % 10),
            linestyle="--",
            linewidth=1.2,
            label=f'{row["sample_name"]} mean E',
        )
    axis.set_xlabel("FRET Efficiency")
    axis.set_ylabel("Normalized bursts (fraction)")
    axis.set_title("Normalized FRET Histograms")
    if histograms or results:
        axis.legend(fontsize="small")
    axis.grid(axis="y", alpha=0.2)


def _histogram_figure(histograms, results, include_gaussian=False):
    figure, axis = plt.subplots(figsize=(9, 4.5))
    _draw_histogram(axis, histograms, results, include_gaussian)
    figure.tight_layout()
    return figure


def _draw_distance(axis, results):
    positions = np.arange(len(results), dtype=float)
    offset = 0.18
    axis.errorbar(
        positions - offset,
        [row["calculated_distance_nm"] for row in results],
        yerr=[row["error_nm"] for row in results],
        fmt="o",
        capsize=5,
        color="#2563eb",
        label="Calculated distance (± error)",
    )
    axis.scatter(
        positions + offset,
        [row["ideal_distance_nm"] for row in results],
        marker="D",
        color="#e67e22",
        label="Ideal static Förster distance",
    )
    axis.set_xticks(positions, [row["sample_name"] for row in results], rotation=20, ha="right")
    axis.set_ylabel("Distance (nm)")
    axis.set_title("Calculated and Ideal Distance Comparison")
    axis.legend()
    axis.grid(axis="y", alpha=0.2)


def _distance_figure(results):
    figure, axis = plt.subplots(figsize=(9, 4.5))
    _draw_distance(axis, results)
    figure.tight_layout()
    return figure


def _combined_smfret_figure(histograms, results, include_gaussian=False):
    figure, (histogram_axis, distance_axis) = plt.subplots(2, 1, figsize=(10, 8))
    _draw_histogram(histogram_axis, histograms, results, include_gaussian)
    _draw_distance(distance_axis, results)
    figure.tight_layout()
    return figure


def _smfret_page(histograms=None, results=None, include_gaussian=False, r0="5.4", error=None):
    histograms = histograms or []
    results = results or []
    histogram_plot_url = None
    distance_plot_url = None
    if histograms and results:
        histogram_plot_url = _figure_data_uri(
            _histogram_figure(histograms, results, include_gaussian)
        )
        distance_plot_url = _figure_data_uri(_distance_figure(results))
    return render_template(
        "smfret.html",
        construct_name=session.get("smfret_handoff", {}).get("name", "PTS sample"),
        r0=r0,
        histograms=histograms,
        results=results,
        include_gaussian=include_gaussian,
        histogram_plot_url=histogram_plot_url,
        distance_plot_url=distance_plot_url,
        histograms_json=json.dumps(histograms),
        results_json=json.dumps(results),
        error=error,
    )


def _analyze_smFRET_pair(histogram_source, histogram_filename, distance_mode, distance_source,
                         manual, r0_value, histogram_index, include_gaussian):
    if Path(histogram_filename).suffix.lower() != ".txt":
        raise ValueError("FRET histogram must be a .txt file.")
    try:
        histogram_rows = parse_histogram_txt(histogram_source)
    except ValueError as exc:
        raise ValueError(f"Histogram '{histogram_filename}': {exc}") from exc
    fit = fit_histogram_peak(histogram_rows)
    counts_total = sum(row["burst_count"] for row in histogram_rows)
    if counts_total <= 0:
        raise ValueError(f"Histogram '{histogram_filename}' has no positive burst counts.")

    histogram = {
        "sample_name": Path(histogram_filename).stem,
        "rows": histogram_rows,
        "fit": fit,
    }
    if distance_mode == "upload":
        if not distance_source:
            raise ValueError(f"Upload a calculated distance .txt file for {histogram['sample_name']}.")
        distance_filename = getattr(distance_source, "filename", None)
        if distance_filename is None:
            distance_filename = getattr(distance_source, "name", "")
        if distance_filename and Path(distance_filename).suffix.lower() != ".txt":
            raise ValueError("Calculated distance data must be a .txt file.")
        try:
            source_stream = getattr(distance_source, "stream", distance_source)
            distance_rows = parse_distance_txt(source_stream)
        except ValueError as exc:
            raise ValueError(f"Distance file '{distance_filename}': {exc}") from exc
    elif distance_mode == "manual":
        sample_name = (manual.get("sample_name") or "").strip()
        if not sample_name:
            raise ValueError("Enter a sample name for each manual distance.")
        try:
            mean_e_text = (manual.get("mean_E") or "").strip()
            mean_e = float(mean_e_text) if mean_e_text else None
            distance_nm = float(manual.get("calculated_distance_nm") or "")
            error_nm = float(manual.get("error_nm") or "")
        except ValueError as exc:
            raise ValueError("Manual distance and error must be numeric; mean E is optional.") from exc
        if not np.isfinite(distance_nm) or distance_nm <= 0:
            raise ValueError("Calculated distance must be a positive finite number.")
        if not np.isfinite(error_nm) or error_nm < 0:
            raise ValueError("Distance error must be a non-negative finite number.")
        if mean_e is not None and not np.isfinite(mean_e):
            raise ValueError("Mean FRET efficiency must be finite.")
        distance_rows = [{
            "sample_name": sample_name,
            "mean_E": mean_e,
            "calculated_distance_nm": distance_nm,
            "error_nm": error_nm,
        }]
    else:
        raise ValueError("Choose upload or manual distance entry for each sample.")

    results = []
    for distance_row in distance_rows:
        mean_e = distance_row["mean_E"] if distance_row["mean_E"] is not None else fit["mean"]
        ideal_distance = calculate_ideal_distance(mean_e, r0_value)
        calculated_distance = distance_row["calculated_distance_nm"]
        delta = calculated_distance - ideal_distance
        results.append({
            **distance_row,
            "mean_E": mean_e,
            "ideal_distance_nm": ideal_distance,
            "R0_nm": r0_value,
            "delta_R_nm": delta,
            "delta_R_percent": delta / ideal_distance * 100.0,
            "histogram_index": histogram_index,
            "histogram_peak_E": fit["mean"],
            "histogram_sigma": fit["sigma"],
            "histogram_R2": fit["r_squared"],
        })
    if results:
        histogram["sample_name"] = results[0]["sample_name"]
    return histogram, results


@app.route("/smfret", methods=["GET", "POST"])
def smfret():
    handoff = session.get("smfret_handoff", {})
    r0 = request.form.get("r0", handoff.get("r0", "5.4"))
    histograms = []
    results = []
    include_gaussian = False
    error = None

    try:
        if request.method == "POST":
            r0_value = _required_float(r0, "Förster radius R0")
            if not np.isfinite(r0_value) or r0_value <= 0:
                raise ValueError("Förster radius R0 must be positive and finite.")
            include_gaussian = request.form.get("include_gaussian") == "1"
            try:
                sample_count = int(request.form.get("sample_count", "1"))
            except ValueError as exc:
                raise ValueError("Invalid number of sample entries.") from exc
            if sample_count < 1:
                raise ValueError("Add at least one sample pair.")

            for index in range(sample_count):
                histogram_file = request.files.get(f"histogram_file_{index}")
                if not histogram_file or not histogram_file.filename:
                    raise ValueError(f"Upload a FRET histogram .txt file for sample {index + 1}.")
                mode = request.form.get(f"distance_mode_{index}", "upload")
                distance_file = request.files.get(f"distance_file_{index}")
                manual = {
                    "sample_name": request.form.get(f"sample_name_{index}", ""),
                    "calculated_distance_nm": request.form.get(f"calculated_distance_nm_{index}", ""),
                    "error_nm": request.form.get(f"error_nm_{index}", ""),
                    "mean_E": request.form.get(f"mean_E_{index}", ""),
                }
                histogram, sample_results = _analyze_smFRET_pair(
                    histogram_file.stream,
                    histogram_file.filename,
                    mode,
                    distance_file,
                    manual,
                    r0_value,
                    index,
                    include_gaussian,
                )
                histograms.append(histogram)
                results.extend(sample_results)
        elif request.args.get("example") == "1":
            r0_value = float(r0)
            examples = [
                (SAMPLE_HISTOGRAM, SAMPLE_DISTANCE),
                (SAMPLE_HISTOGRAM_UNGLYCOSYLATED, SAMPLE_DISTANCE_UNGLYCOSYLATED),
            ]
            for index, (histogram_path, distance_path) in enumerate(examples):
                with histogram_path.open("r", encoding="utf-8") as histogram_source:
                    with distance_path.open("r", encoding="utf-8") as distance_source:
                        histogram, sample_results = _analyze_smFRET_pair(
                            histogram_source,
                            histogram_path.name,
                            "upload",
                            distance_source,
                            {},
                            r0_value,
                            index,
                            False,
                        )
                histograms.append(histogram)
                results.extend(sample_results)
    except (ValueError, UnicodeDecodeError, OSError) as exc:
        error = str(exc)
        histograms = []
        results = []

    return _smfret_page(histograms, results, include_gaussian, r0, error)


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
        "delta_R_nm",
        "delta_R_percent",
        "mean_E",
        "R0_nm",
        "histogram_peak_E",
        "histogram_sigma",
        "histogram_R2",
    ])
    for row in results:
        writer.writerow([
            row["sample_name"],
            row["ideal_distance_nm"],
            row["calculated_distance_nm"],
            row["error_nm"],
            row["delta_R_nm"],
            row["delta_R_percent"],
            row["mean_E"],
            row["R0_nm"],
            row.get("histogram_peak_E"),
            row.get("histogram_sigma"),
            row.get("histogram_R2"),
        ])
    return Response(output.getvalue(), mimetype="text/csv", headers={"Content-Disposition": "attachment; filename=smfret_results.csv"})


def _download_smfret_plot(image_format):
    try:
        histograms = json.loads(request.form.get("histograms_json", "[]"))
        results = json.loads(request.form.get("results_json", "[]"))
    except json.JSONDecodeError as exc:
        raise ValueError("Invalid smFRET plot data.") from exc
    if not histograms or not results:
        raise ValueError("Histogram and distance results are required to create the plot.")
    include_gaussian = request.form.get("include_gaussian") == "1"
    figure = _combined_smfret_figure(histograms, results, include_gaussian)
    output = io.BytesIO()
    figure.savefig(output, format=image_format, dpi=150)
    plt.close(figure)
    if image_format == "png":
        mimetype, extension = "image/png", "png"
    else:
        mimetype, extension = "image/svg+xml", "svg"
    output.seek(0)
    return send_file(
        output,
        mimetype=mimetype,
        as_attachment=True,
        download_name=f"smfret_plot.{extension}",
    )


@app.post("/smfret/download-plot")
def download_smfret_plot():
    return _download_smfret_plot("png")


@app.post("/smfret/download-plot-svg")
def download_smfret_plot_svg():
    return _download_smfret_plot("svg")


if __name__ == "__main__":
    app.run(debug=True)
