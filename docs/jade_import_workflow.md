# Jade TXT Import Workflow

This project supports two Jade TXT workflows.

## 1. Analyze a Jade Measurement TXT Directly

If Jade exported a measured pattern as a TXT file with metadata followed by `2theta intensity`, you can analyze it directly:

```powershell
python -m xrd_analyzer.cli analyze .\my_measurement.TXT
```

You do not need to clean the header manually. The parser now ignores Jade metadata rows such as:

- `Filename`
- `ScanningMode`
- `Start`
- `Stop`
- `Step`

and only reads the numeric pattern rows.

## 2. Convert Jade Card TXT Exports into Reference JSON

If Jade exported one or more PDF/search result cards as TXT, convert them into a library JSON:

```powershell
python -m xrd_analyzer.cli build-jade-reference .\jade_card_exports --output .\generated\reference_jade_cards.json
```

You can also run the helper script directly:

```powershell
python .\scripts\build_reference_from_jade_exports.py .\jade_card_exports --output .\generated\reference_jade_cards.json
```

Optional flags:

- `--min-relative-intensity 5.0`
- `--category "jade card export"`
- `--skipped-log .\generated_logs\jade_skipped.txt`

## 3. Use the Generated Reference in Analysis

```powershell
python -m xrd_analyzer.cli analyze .\my_measurement.TXT --reference .\generated\reference_jade_cards.json
```

Or merge it with existing libraries:

```powershell
python .\scripts\merge_reference_libraries.py .\data .\generated\reference_jade_cards.json --output .\generated\reference_merged.json
```

## Recommended Practice

- Use Jade card TXT exports only for cards you intentionally exported.
- Keep the generated JSON separate from the built-in `data` folder until you validate it.
- Prefer CIF/public references for broad redistribution.
- Use your own Jade measurement TXT exports freely as local empirical comparison data.
