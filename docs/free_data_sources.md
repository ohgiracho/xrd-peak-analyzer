# Free XRD Data Sources

These are the most practical free sources for building the next version of the analyzer.

## 1. Crystallography Open Database

- URL: https://www.crystallography.net/cod/
- Best for: broad crystal structure coverage
- Use in this project: download CIF files, calculate expected powder patterns, and save them into the local reference JSON format

## 2. Materials Project

- URL: https://materialsproject.org/
- Best for: inorganic and materials science structures
- Use in this project: fetch structures through the API, then generate simulated XRD patterns

## 3. AMCSD

- URL: https://www.rruff.net/amcsd/
- Best for: minerals and mineral structures
- Use in this project: add mineral-focused CIF entries and phase metadata

## 4. RRUFF

- URL: https://www.rruff.info/
- Best for: mineral reference patterns and experimental data
- Use in this project: compare simulated references with experimental mineral patterns and extend metadata

## 5. USGS Geologic Materials XRD Library

- URL: https://www.usgs.gov/data/updated-x-ray-diffractogram-library-geologic-materials
- Best for: geologic and mineral diffractogram references
- Use in this project: benchmark experimental-profile workflows

## Recommended Build Strategy

For a solid free version of the program, use this order:

1. Start with COD or Materials Project CIF files.
2. Convert the CIF files to peak references with `scripts/build_reference_from_cif.py`.
3. Merge multiple generated JSON libraries with `scripts/merge_reference_libraries.py`.
4. Inspect the result with `scripts/summarize_reference_libraries.py`.
5. Store the generated peak metadata in a local JSON library.
6. Add phase-level notes manually for interpretation quality.
7. For mineral-heavy work, extend the library with AMCSD, RRUFF, and USGS references.

## What To Avoid Early

- Designing the whole system around a paid database export format
- Assuming a single wavelength
- Matching only by raw `2theta` without also calculating `d-spacing`
- Explaining peaks without tracking the source phase and `hkl`
