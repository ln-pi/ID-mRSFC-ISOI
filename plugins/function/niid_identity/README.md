# NIID identity: can the same mouse be recovered across weeks?

An independent A–E figure for SeedFC/noGSR and FourNetworks (14 ROIs, 91 unique edges). It reads two Core-validated **series directories**, identified as Aseries and Nseries by their saved metadata, not by the order of CLI arguments. It can join a fresh batch as an opt-in function, or read already saved EdgeStores without rerunning Core. Neither NIID Figure nor the SeedFC supplement is an input.

## Run as a function in a fresh SeedFC batch

From the project root in the project Python environment:

```powershell
python run.py --configs configs/SeedFC_Aseries_noGSR.yaml configs/SeedFC_Nseries_noGSR.yaml --start seedfc --function niid_identity
```

The function is off unless enabled (via `--function` or in both series configurations). It runs once after both series complete their stages and publishes inside the same batch under `compare/`. This route uses `configs/niid_identity.yaml`; it does not use `--paper-config`. It requires a fresh A/N batch that includes `edges` and the full `report`; single-stage, partial-report, and resume runs are not supported. Add `--dry-run` to validate the plan without allocating an output batch. Further standalone style edits can reuse the resulting numbers.

## Compute from saved A/N EdgeStores

Run in the project root with the project environment active:

```powershell
$batch = 'data/output/Batch_20261208-140936Z_SeedFC-AN-noGSR_Core-NIID'
$a = Join-Path $batch 'SeedFC-Aseries-noGSR_00w-13w_10mice_2run_25ee5cc7'
$n = Join-Path $batch 'SeedFC-Nseries-noGSR_00w-13w_14mice_2run_beee4549'
$dest = 'data/output/NIID_Identity_140936-' + (Get-Date -Format 'yyyyMMdd-HHmmss')
python -m plugins.function.niid_identity.workflow compute $a $n --config configs/niid_identity.yaml --destination $dest
```

The command requires a new destination outside both source series/batches. The numerical and report folders are published together after validation. Swap `$a` and `$n` if desired; series roles and processing order stay the same.

## Rerender existing numbers only

Copy the YAML and edit only `render` (e.g. choose another already stored example week or change the colors/dimensions). Use a new output root, outside the original identity output:

```powershell
Copy-Item configs/niid_identity.yaml configs/niid_identity_style.yaml
# Edit only the render mapping in configs/niid_identity_style.yaml.
$restyled = 'data/output/NIID_Identity_Restyle-' + (Get-Date -Format 'yyyyMMdd-HHmmss')
python -m plugins.function.niid_identity.workflow render (Join-Path $dest 'compare/results/niid_identity') --config configs/niid_identity_style.yaml --destination $restyled
```

The new root contains only the report subdirectory and refers back to the verified numeric index. Numerical tables, hashes and source batches are untouched. A different `analysis` mapping is rejected with an instruction to compute a new numeric bundle.

## What the panels measure

| Panel | Estimand and display |
| --- | --- |
| A | A/N share the same axes. For each mouse, compute `1−Pearson r` inside each Run against the same mouse at 03w (**post-injection**), then average the two distances. Thin lines are individual mice; thick lines are series means. Missing values make gaps. |
| B | Within the same series, Run01 queries Run02 in the same week. Only animals with two valid nonconstant patterns are eligible. Reverse-direction results are saved separately. |
| C | Equal-sized matrices for default 04w and 13w queries against same-series 03w candidates, sharing a Pearson color scale. Truth and best/tied candidates are marked by animal IDs and stored match rows, not by matrix position. |
| D | The same queries as C. Margin is true-mouse r minus the **highest** other-mouse r. It is not `self_match_advantage` (true r minus the *mean* other-mouse r). All tied highest-other IDs are retained. |
| E | Unique top-1 hits divided by evaluable queries, with the actual numerator/denominator. No chance line. |

C–E first average the two valid Fisher-z FC edge vectors within a mouse-week and then compute Pearson r on those averaged patterns. They use a fixed, within-series 03w candidate pool comprising all reference-eligible mice. A mouse does not lose its candidate column if a later query is missing. `weekly_intersection` is a separate sensitivity analysis where both rows and columns are restricted to that week's intersection of eligible reference and follow-up animals. It is saved but not mixed into C–E.

An evaluated highest-score tie is a non-hit; scores within the absolute `tie_tolerance` of the highest score are tied. Rank counts the candidates beating the true score by more than the tolerance, plus one. Margin itself is unrounded. Missing queries or true candidates, nonfinite true correlations and absent valid impostors are not included in the denominator. Their scores or rates are blank when not estimable; audits distinguish excluded and evaluated cases. These are descriptive identification results: B and E also differ in Run handling and candidate rosters, so their contrast does not isolate elapsed time, and a lower hit rate is not evidence that between-mouse heterogeneity increased.

## Published products

- `compare/results/niid_identity/`: `pattern_change_mouse.csv`, `pattern_change_week.csv`, `matches.csv`, `weekly_summary.csv`, `roster_audit.csv`, `matrices.npz`, `matrix_index.json`, `analysis_config.json`, `numerical_identity.json`, `index.json`.
- `matrix_index.json` gives the logical keys and each array's `row_ids`, `column_ids` and NPZ key. The match key is `(series, match_type, cohort, query_week, reference_week, query_run, reference_run, mouse)`. `mean_runs` denotes the average-FC view. `highest_other_ids` and `top_ids` are JSON lists in the CSV. The numerical receipt binds the analysis, input/data-identity hashes, computation code and table bytes.
- `compare/report/niid_identity/`: `main_figure` and `panel_A` through `panel_E` in PDF, SVG and PNG by default; `caption.md`, `methods.md`, `manifest.json` and `index.json`. The render manifest links to the numerical index and records the effective style, numerical hash and panel details.

## Local acceptance checks

```powershell
python -m unittest discover -s tests -p 'test_niid_identity*.py' -v
```

The local test suite checks ties, invalid rows, candidate-pool changes, ID-based joins and checksum-verified style-only rerendering. Historical regression is conditional on the saved reference batch being present: panel A joins the available-paired mouse rows from the existing NIID numerical tables; panel B checks the individual same-week self correlations against Core reliability. Nseries 04w/09w/13w hit counts are additionally checked for the separately saved **weekly-intersection** analysis. The historical comparison files are test references only, not runtime dependencies.

Previously published A–F reports are left unchanged. Their verified numeric bundles can be rendered directly as A–E with the new renderer.
