# PTS-FRET Studio

**PTS-FRET Studio** is a modular Flask web app for planning and analyzing single-molecule FRET (smFRET) experiments on mucin Proline-Threonine-Serine (PTS) constructs—sugar-coated protein segments that help give mucus its gel-like structure.

Each of the three tabs works **standalone** (with a **Load Example** button), and Step 1 can optionally hand off construct values directly to Step 2.

---

## Features

### 1. Construct Designer (`design.py`)
- **Input:** Enter PTS sequences manually or upload an `.xlsx` Excel file (names + sequences).
- **Scaffolds:** Choose **None (PTS only)**, **HEK scaffold**, or **bac scaffold**.
- **Validation & Variants:** Cleans and validates standard 20 amino acids; optional mutant series generator (substitutions such as `P → A` and length truncations).
- **Outputs:** Length, P/T/S composition, net charge (pH 7.4), MW, and $\varepsilon_{280}$ in a comparison table and chart, plus **CSV/FASTA** downloads and **Send to Labeling** (passes name, rounded MW, and $\varepsilon_{280}$ to Tab 2).
- **Help:** Hover or focus the `?` badge beside PTS and key parameters for short definitions.

### 2. Labeling & QC Planner (`labeling.py`)
Split into three independent calculators (run any card separately):
- **Card A — Protein Stock Calculator:** $A_{280}$ and $\varepsilon_{280}$ (default path length `1.0 cm`, optional MW) → stock concentration in µM (and mg/mL), with a button to send the value directly to Card B without clearing Card B's other fields.
- **Card B — Reaction Planner:** Stock concentrations, target volume, and molar ratio → pipetting volumes (protein, dye, buffer), a low-volume warning when dye volume is below `1 µL`, and final DMSO % (assumes 100% DMSO dye stock; flags > 5%).
- **Card C — Post-Labeling Concentration & DOL:**
  - **Alexa Fluor 488:** $A_{494}$, $\varepsilon_{\text{dye}} = 73{,}000\text{ M}^{-1}\text{cm}^{-1}$, $CF_{280} = 0.11$
  - **Alexa Fluor 594:** $A_{590}$, $\varepsilon_{\text{dye}} = 92{,}000\text{ M}^{-1}\text{cm}^{-1}$, $CF_{280} = 0.56$
  - **Custom Dye:** Editable parameters
  - Default path length `1.0 cm`. Validates corrected absorbance, adjusts optimal DOL targets by number of labeling sites, and outputs final protein µM, final dye µM, **Protein:Dye ratio**, and **DOL (%)** with QC status flags.
- **Outputs:** Session batch table for tracking multiple labeled samples, **CSV** export (single or batch), and **Load Example**.
- **Help:** Hover or focus the `?` badges beside CF280 and DOL for short definitions.

### 3. smFRET Analyzer (`smfret.py`)
- **Inputs:** Add multiple samples, each with a headerless Mathematica-style `.txt` histogram and either a matching distance `.txt` file or manual distance values:
  - **FRET histogram (`.txt`):** `{bin_center, burst_count, bin_width}`
  - **Distance file (`_Dist.txt`):** `{"sample_name", mean_E, distance, error}` — or enter values manually (sample name, calculated distance, error in nm, optional `mean_E`).
- **Ideal Distance (Static Förster):** Calculates $R_{\text{ideal}} = R_0\left(\frac{1}{E} - 1\right)^{1/6}$ using an editable Förster radius $R_0$ (default `5.4 nm`) and `mean_E` (falling back to the histogram's Gaussian peak $E$ if omitted).
- **Outputs:** Overlaid normalized histograms, optional per-sample Gaussian fits (peak $E$, $\sigma$, $R^2$), calculated (`± error`) vs. ideal distance comparison, distance deltas ($\Delta R$), and **CSV / PNG / editable SVG** downloads.
- **Help:** Hover or focus the `?` badges beside $R_0$ and the text-file uploads for definitions and expected row formats.

---

## Project Structure

```text
PTS-FRET-Studio/
├── app.py              # Flask routes and tab navigation
├── design.py           # Tab 1: validation, scaffolds, Excel import, metrics
├── labeling.py         # Tab 2: stock, reaction planner, and DOL calculations
├── smfret.py           # Tab 3: .txt parsing, histogram fit, ideal distance
├── requirements.txt    # Python dependencies (incl. Flask, NumPy, SciPy, pandas, Matplotlib, openpyxl)
├── sample_data/        # Two paired smFRET .txt examples and other samples
├── templates/          # HTML pages (base, design, labeling, smfret)
├── static/style.css    # Responsive card-based styling
└── tests/              # unittest suite (test_app, test_design, test_labeling, test_smfret)
```

---

## What to Expect with Load Example

- **Construct Designer:** Loads a sample PTS sequence and displays its calculated length, P/T/S percentages, charge, MW, $\varepsilon_{280}$, and composition chart.
- **Labeling & QC:** Populates Cards A, B, and C with example readings, returning stock concentration (µM and mg/mL), pipetting volumes with final DMSO %, final protein and dye concentrations, Protein:Dye ratio, and DOL (%) QC status.
- **smFRET Analyzer:** Loads two paired example samples, overlays their normalized FRET histograms, and plots calculated (`± error`) vs. ideal static Förster distances alongside their distance delta.

Examples are for demonstrating the workflow and are not experimental recommendations.

---

## Quick Start

1. **Clone and enter the folder:**
   ```bash
   git clone [https://github.com/azrotem/PTS-FRET-Studio.git](https://github.com/azrotem/PTS-FRET-Studio.git)
   cd PTS-FRET-Studio
   ```

2. **Create and activate a virtual environment:**
   - **Windows (PowerShell):**
     ```powershell
     python -m venv .venv
     .\.venv\Scripts\Activate.ps1
     ```
   - **macOS / Linux:**
     ```bash
     python3 -m venv .venv
     source .venv/bin/activate
     ```

3. **Install dependencies and run:**
   ```bash
   pip install -r requirements.txt
   python app.py
   ```

Open the URL printed in the terminal (usually `http://127.0.0.1:5000`) and use the top navigation bar to open any tab.

---

## Running Tests

```bash
python -m unittest discover -s tests -v
```