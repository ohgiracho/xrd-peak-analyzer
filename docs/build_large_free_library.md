# Build A Larger Free XRD Library

This guide shows how to scale the app from a small starter library to a broader automatic search library.

## Goal

The best workflow is:

1. collect free CIF files from open sources
2. convert CIF files into local XRD reference JSON files
3. merge those JSON files into one larger library
4. drop the resulting JSON files into the app `data/` folder
5. let the app search the whole folder automatically

## Recommended Free Sources

- COD: broad crystal structure coverage
- Materials Project: strong for inorganic materials
- AMCSD: strong for minerals
- RRUFF: useful for minerals and experimental reference context

See `docs/free_data_sources.md` for source links.

## Install Optional Dependency

The CIF conversion step requires `pymatgen`.

```powershell
pip install -r .\requirements-optional.txt
```

## Step 1. Build a JSON library from downloaded CIF files

Example for a recursive COD-style folder:

```powershell
python .\scripts\build_reference_from_cif.py .\downloaded_cifs\cod `
  --recursive `
  --source-name cod `
  --output .\generated\reference_cod.json `
  --skipped-log .\generated\reference_cod_skipped.txt
```

Windows shortcut script:

```powershell
powershell -ExecutionPolicy Bypass -File .\scripts\import_cif_library.ps1 `
  -CifSourcePath .\downloaded_cifs\cod `
  -SourceName cod `
  -PublishToData
```

If you downloaded the official COD ZIP archive, you can point the script directly to the ZIP:

```powershell
powershell -ExecutionPolicy Bypass -File .\scripts\import_cif_library.ps1 `
  -CifSourcePath .\downloaded_cifs\cod-cifs-mysql.zip `
  -SourceName cod `
  -PublishToData
```

Example for AMCSD:

```powershell
python .\scripts\build_reference_from_cif.py .\downloaded_cifs\amcsd `
  --recursive `
  --source-name amcsd `
  --output .\generated\reference_amcsd.json
```

Useful options:

- `--max-files 5000`: test on a subset first
- `--min-relative-intensity 5.0`: keep only stronger reflections
- `--overrides .\examples\cif_overrides.sample.json`: add custom phase metadata

## Step 1B. Build a JSON library from RRUFF DIF files

If you downloaded the official `DIF.zip` archive from RRUFF, you can convert it directly:

```powershell
python .\scripts\build_reference_from_rruff_dif.py .\downloaded_cifs\rruff\DIF.zip `
  --output .\generated\reference_rruff_dif.json `
  --skipped-log .\generated_logs\reference_rruff_dif_skipped.txt
```

This path is useful when you want experimental mineral powder references rather than simulated peaks from CIF files.

## Step 1C. Build a JSON library from AMCSD AMC files

If you downloaded the official `amc.zip` archive from AMCSD, you can convert it directly:

```powershell
python .\scripts\build_reference_from_amc.py .\downloaded_cifs\amcsd\amc.zip `
  --output .\generated\reference_amcsd_amc.json `
  --skipped-log .\generated_logs\reference_amcsd_amc_skipped.txt
```

Useful options:

- `--max-files 1000`: test on a subset first
- `--wavelength CuKa`: change the simulated XRD wavelength when needed

## Step 2. Merge multiple generated libraries

```powershell
python .\scripts\merge_reference_libraries.py `
  .\generated\reference_cod.json `
  .\generated\reference_amcsd.json `
  .\generated\reference_rruff_dif.json `
  .\generated\reference_amcsd_amc.json `
  --output .\generated\reference_merged.json
```

You can also merge an entire folder:

```powershell
python .\scripts\merge_reference_libraries.py .\generated --output .\generated\reference_merged.json
```

## Step 3. Summarize what you built

```powershell
python .\scripts\summarize_reference_libraries.py .\generated
```

This prints:

- how many JSON files were found
- how many unique phase IDs are present
- category counts

## Step 4. Use the larger library in the app

You have two good options:

### Option A. Keep many JSON files in `data/`

- easiest to manage incrementally
- the app already searches the whole `data/` folder by default

### Option B. Use one merged JSON file

- simpler distribution
- good when sharing a frozen release folder

## Suggested Folder Layout

```text
xrd_peak_analyzer/
|- downloaded_cifs/
|  |- cod/
|  |- amcsd/
|- generated/
|  |- reference_cod.json
|  |- reference_amcsd.json
|  |- reference_merged.json
|- data/
|  |- reference_library.sample.json
|  |- reference_library.na_cro2.json
|  |- reference_library.broad_starter.json
```

## Practical Advice

- Start with a few hundred or a few thousand CIF files, not the whole world at once.
- Keep target-specific libraries and broad impurity libraries separate at first.
- Review duplicate phases before trusting final results.
- Add important custom notes for phases that you care about often.
- Experimental XRD references are still helpful for edge cases, but CIF-based simulated references scale much better.
