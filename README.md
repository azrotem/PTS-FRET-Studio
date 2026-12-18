# PTS-FRET Studio

**PTS-FRET Studio** is a modular Flask web application for planning, executing, and analyzing single-molecule FRET (smFRET) experiments on mucin Proline-Threonine-Serine (PTS) protein constructs.

The application is organized into **three independent tabs** that mirror the experimental workflow:
1. **Construct Designer** — Design PTS sequences and mutant series, calculate biophysical properties, and export FASTA/CSV files.
2. **Labeling & QC Planner** — Plan fluorescent dye labeling or Sortase A ligation reactions and calculate Degree of Labeling (DOL) from UV-Vis measurements.
3. **smFRET & Polymer Analyzer** — Fit FRET efficiency histograms, convert efficiencies to inter-dye distances, and estimate polymer persistence length ($l_p$).

Every tab works **completely standalone** (with its own **Load Example** button), and also includes an optional **"Send to Next Step"** button to pass construct parameters seamlessly into the next module.

---

## Features & Specifications

### Tab 1: Construct Designer (`design.py`)
- **Input:**
  - Base PTS amino acid sequence (with optional flanking scaffold containing a `[PTS]` placeholder).
  - Sequence validation: strips whitespace/newlines, converts to uppercase, rejects empty sequences, and raises a clear error listing any characters outside the 20 standard amino acids (`ACDEFGHIKLMNPQRSTVWY`).
  - Optional **Mutant Series Generator**: automatically generate variants from the base sequence, such as:
    - Systematic substitutions (e.g., `P → A` or `T → S` at specified fractions or all positions).
    - Length truncations (e.g., 50%, 75%, 100% of the PTS region).
- **Calculations:**
  - Sequence length, P/T/S residue counts and percentages, and estimated net charge at pH 7.4.
  - Average molecular weight (Da / kDa) and theoretical molar extinction coefficient at 280 nm ($\varepsilon_{280}$, assuming reduced cysteines).
- **Outputs:**
  - Interactive comparison table and bar chart of P/T/S composition across constructs.
  - **Download CSV** and **Download FASTA** buttons.
  - **Send to Labeling** button (pre-fills construct name, MW, and $\varepsilon_{280}$ in Tab 2).
  - **Load Example** button with realistic sample PTS constructs.

### Tab 2: Labeling & QC Planner (`labeling.py`)
- **Part A — Reaction Planner:**
  - Input protein stock concentration (µM), reaction volume (µL), dye stock concentration (mM), and target dye-to-protein molar ratio (e.g., 5:1 for maleimide dyes, or stoichiometry for Sortase A ligation).
  - Outputs exact pipetting volumes (µL of protein stock, dye stock, and buffer) and calculates final DMSO percentage (displaying a warning if DMSO exceeds 5%).
- **Part B — UV-Vis Degree of Labeling (DOL) Calculator:**
  - Built-in fluorophore presets (e.g., **Alexa Fluor 488 maleimide**, **Alexa Fluor 594 maleimide**, plus a **Custom Dye** option) with their $\varepsilon_{\text{dye}}$, peak wavelength, and $CF_{280}$ correction factor.
  - Input $A_{280}$, $A_{\text{dye}}$, protein $\varepsilon_{280}$, and path length (default 1 cm).
  - Calculates corrected protein concentration:
    $$C_{\text{protein}} = \frac{A_{280} - (A_{\text{dye}} \cdot CF_{280})}{\varepsilon_{280} \cdot l}$$
  - Calculates dye concentration ($C_{\text{dye}} = \frac{A_{\text{dye}}}{\varepsilon_{\text{dye}} \cdot l}$) and **DOL (%)** ($100 \times C_{\text{dye}} / C_{\text{protein}}$) with clear QC status flags (under-labeled, optimal, or over-labeled).
- **Outputs:**
  - **Download CSV** summary of the reaction protocol and QC results.
  - **Send to smFRET Analysis** button (pre-fills construct name, sequence separation $N$, and dye pair Förster radius $R_0$ in Tab 3).
  - **Load Example** button.

### Tab 3: smFRET & Polymer Analyzer (`smfret.py`)
- **Input:**
  - Upload one or more CSV files containing FRET efficiency ($E$) values (expected columns: `construct`, `sequence_length`, `fret_efficiency`), or click **Load Example** to load the built-in sample dataset from `sample_data/sample_smfret.csv`.
  - Customizable Förster radius $R_0$ (default `5.4 nm` for Alexa Fluor 488 / 594).
- **Calculations:**
  - Fit a Gaussian curve to each construct's FRET efficiency histogram to extract mean $E$ and standard deviation ($\sigma$).
  - Convert mean $E$ to inter-dye distance $R$ using:
    $$R = R_0 \left(\frac{1}{E} - 1\right)^{1/6}$$
  - When multiple construct lengths are present, fit a **Worm-Like Chain (WLC)** model (assuming contour length $L = N \times 0.38\text{ nm}$) to estimate the polymer **persistence length ($l_p$)**.
- **Outputs:**
  - Fitted FRET histogram plots and an $R$ (or $E$) vs. sequence length polymer plot.
  - Summary table of fitted parameters ($E_{\text{mean}}$, $\sigma$, $R$, $l_p$).
  - **Download CSV** (fitted parameters) and **Download Plot (PNG)** buttons.

---

## Project Structure

```text
pts-fret-studio/
├── app.py                  # Flask routes and tab navigation
├── design.py               # Tab 1 backend: sequence validation, metrics, mutant series
├── labeling.py             # Tab 2 backend: pipetting planner & UV-Vis DOL calculator
├── smfret.py               # Tab 3 backend: Gaussian fitting, R calculation, WLC fit
├── requirements.txt        # Python dependencies
├── sample_data/
│   └── sample_smfret.csv   # Sample smFRET dataset for one-click testing
├── templates/
│   ├── base.html           # Shared modern layout and top navigation tabs
│   ├── design.html         # Tab 1 UI
│   ├── labeling.html       # Tab 2 UI
│   └── smfret.html         # Tab 3 UI
├── static/
│   └── style.css           # Clean, responsive card-based styling
└── tests/
    ├── test_design.py      # Unit tests for construct design & validation
    ├── test_labeling.py    # Unit tests for reaction planner & DOL calculations
    └── test_smfret.py      # Unit tests for Gaussian fitting & WLC model