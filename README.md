# XRD Peak Analyzer — Battery Materials Screening

An open-source, offline-capable XRD first-pass phase screening and battery cathode diagnostics tool built with **Python, SciPy, Plotly, and Streamlit** (plus a CLI and legacy Tkinter desktop GUI).

Designed for rapid laboratory verification of battery electrodes and ceramic precursors without paid commercial databases: peak detection with morphological background subtraction, periodic-table element filtering, HighScore-style reference stick overlays, Scherrer crystallite sizing, layered-oxide structural metrics, and multi-pattern comparison.

---

## Key Capabilities

- **Interactive Diffraction Plot + Reference Stick Overlay (`app.py`, `web_charts.py`)**
  - Dual-panel shared-X Plotly visualization: measured XRD curve (Raw or Background-Subtracted, `Linear / √I / Log10` Y-axis) aligned directly above multi-phase reference stick patterns with `(hkl)` and `d`-spacing tooltips.
  - Non-overlapping `(hkl)` peak annotations and role-coded markers (`Primary`, `Impurity`, `Unexplained`).
- **Curated Battery Reference Library + Element Filtering (`reference_db.py`, `matching.py`)**
  - Built-in lightweight curated library (**66 phases** across layered cathodes NCM111/523/622/811, NCA, LCO, LFP, LTO, NaCrO₂, Na₂CrO₄, Li-S interlayers VN/FeS₂/Li₂S/S₈, and common hydroxide/carbonate/oxide impurities) with instant cached loading.
  - Optional full open-mineral DB support (`amcsd_amc.json`, `rruff_dif.json` when present locally) with automatic exclusion of non-ambient high-pressure gas solids and intensity-correlation-aware scoring.
  - Chemistry presets & manual **Required / Allowed / Excluded** element filters, plus automatic Bragg-law conversion for `Cu Kα`, `Co Kα`, `Mo Kα`, or custom wavelengths.
- **Battery R&D Structural Diagnostics (`battery_metrics.py`, `peak_detection.py`)**
  - Layered-oxide `I(003)/I(104)` cation-mixing ratio assessment.
  - `(006)/(102)` and `(108)/(110)` doublet splitting check.
  - Least-squares hexagonal lattice parameter estimation (`a`, `c`, `c/a`).
  - Valley-aware peak **FWHM** and **Scherrer crystallite size `D (nm)`** calculation.
- **Multi-Pattern Comparison & Clean Exports (`view_model.py`)**
  - Stacked comparison of 2–4 XRD patterns (e.g., `NCM622 Pristine vs Cycled`) with Δ2θ / Δd peak-shift tables and metric deltas.
  - 1-click export to **CSV** (Origin/Excel ready), **1-page self-contained HTML report**, **TXT**, and **JSON**.

---

## Quick Start (Web App)

```powershell
pip install -r requirements.txt
streamlit run app.py
```

Includes 1-click built-in demo datasets in `examples/`:
- `demo_ncm622_pristine.txt` & `demo_ncm622_cycled.txt`
- `demo_nacro2_rgo.txt`
- `sample_graphite_profile.txt` & `sample_nacro2_peaklist.txt`

---

## CLI Usage

```powershell
# Analyze a profile using the curated battery DB and element filter
python -m xrd_analyzer.cli analyze .\examples\demo_ncm622_pristine.txt --scope battery_curated --allow-elements Li,Ni,Co,Mn,O

# Analyze Jade measurement TXT export and export JSON
python -m xrd_analyzer.cli analyze .\examples\sample_jade_measurement_export.txt --json-out .\outputs\report.json
```

---

## Project Layout

```text
xrd_peak_analyzer/
├─ app.py                         # Streamlit Web App entrypoint
├─ .streamlit/config.toml         # Light scientific theme configuration
├─ requirements.txt               # Lightweight dependencies for Streamlit Cloud
├─ requirements-optional.txt      # Optional pymatgen for building CIF/AMC libraries
├─ data/                          # Curated JSON reference libraries
├─ examples/                      # Demo XRD profiles & peak lists (.txt)
├─ scripts/                       # Reference library builders (CIF/AMC/RRUFF/Jade)
├─ tests/                         # Unit & integration tests (unittest)
└─ xrd_analyzer/
   ├─ analysis.py                 # Main screening pipeline & element filtering
   ├─ battery_metrics.py          # Layered-oxide metrics & multi-pattern comparison
   ├─ cli.py                      # Command-line interface
   ├─ gui.py                      # Legacy offline Tkinter GUI
   ├─ jade_txt.py                 # Jade TXT measurement & card export parser
   ├─ matching.py                 # Phase scoring (coverage, support, intensity correlation)
   ├─ models.py                   # Core dataclasses & Bragg helper
   ├─ parser.py                   # Strict numeric parser (.txt/.xy/.csv/.dat/Jade)
   ├─ peak_detection.py           # Morphological baseline, peak finding, FWHM & Scherrer
   ├─ reference_db.py             # Cached DB loader, element parser, wavelength conversion
   ├─ reporting.py                # Text report formatter
   ├─ view_model.py               # UI-agnostic view model, CSV & HTML report exporters
   ├─ web_charts.py               # Plotly figure builders (diffraction + stick overlay)
   └─ web_styles.py               # Custom Streamlit CSS & KPI cards
```

---

## Building Large Local Reference Libraries (Optional)

For offline full-DB workflows, see [build_large_free_library.md](docs/build_large_free_library.md) and [jade_import_workflow.md](docs/jade_import_workflow.md). Note that large third-party archives (`amcsd_amc.json`, `rruff_dif.json`) and local Jade PDF card exports (`reference_library.jade_local_exports.json`) are intentionally excluded via `.gitignore`.

---

## Scientific Scope Notice

This tool is designed for **rapid first-pass phase screening and relative structural trend tracking** in laboratory R&D. It does **not** perform full-profile Rietveld refinement, Kα2 stripping, or quantitative phase-fraction fitting; final phase identification should always be verified against primary crystallographic references (CIF) and complementary characterization.
