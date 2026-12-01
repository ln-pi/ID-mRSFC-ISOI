# NIID manuscript figure

`niid_figure` is disabled by default. Enable it on a fresh, full Aseries/Nseries
batch. Both series must use the same processing branch, compatible partitions,
weeks, Runs, and ROI/edge order. The plugin reads the two EdgeStores generated
in that batch, checks their provenance and labels, then publishes the numerical
products and figures together. No separate saved-result NIID command is needed.
Records are keyed by `(series, mouse_id)`.

## Run

From the main worktree, in the project Python environment:

```powershell
# Native raw recordings: use matching native A/N configs, raw paths and masks.
python run.py --configs configs/Native_A_NIID.yaml configs/Native_N_NIID.yaml --start preprocess --function niid_figure --paper-config configs/niid_figure.yaml

# Existing trusted FC tables: same native-style configs, one FC source per config in order.
python run.py --configs configs/Import_A_NIID.yaml configs/Import_N_NIID.yaml --start edges --import-fc "<A series output or correlation directory>" --import-fc "<N series output or correlation directory>" --function niid_figure --paper-config configs/niid_figure.yaml

# Organized SeedFC as a configured source instead of native raw processing/import.
python run.py --configs configs/SeedFC_Aseries_noGSR.yaml configs/SeedFC_Nseries_noGSR.yaml --start seedfc --function niid_figure --paper-config configs/niid_figure.yaml
```

Names beginning with `Native_` or `Import_` above are examples for user configs,
not shipped files. For existing FC, preserve the source dataset/mouse/week/Run
and atlas settings when making the native-style config copies. Disable external
source adapters in the copies and explicitly use `preprocess.gsr: false` for
verified noGSR input. Import takes labeled correlation pickle tables, not an
EdgeStore, a ZIP archive, or the parent of both series. Only use trusted pickles.
For native raw processing the masks, preprocessing paths, selected atlas, and
`descriptive.network_mapping` must match the paper; the stock native configs
are not preconfigured for this FourNetworks paper. `--start fc` is also valid
when the native preprocessing products already exist.

Omit `--paper-config` to use `configs/niid_figure.yaml`. `--output-root` chooses
the parent of the new batch. Use `--dry-run` to check the batch preflight without
creating output. Changing presentation settings still means running a new NIID
batch from an input source. Current settings include D/F and omit G/H if the
required evidence is unavailable. Geometry remains independently selectable
with `--function geometry`; it is not replaced by the NIID figure.
NIID covers the manuscript panels for the selected atlas and two ordered Runs.
Geometry additionally publishes per-series, per-atlas mouse-distance matrices,
all-prior-week displacement, directional fingerprinting and candidate/trajectory
inference, pair-level crossvalidated differences with alternative noise weights,
and within-series GSR/noGSR pair comparisons. For a compatible A/N pipeline,
repeat `--function` to enable both plugins.

### Import the historical FourNetworks/noGSR FC tables

The following PowerShell example prepares independent import configuration copies
without modifying the source configs. It uses a fresh temporary config directory
and the project’s Python interpreter. The output location is the normal project
output unless you add `--output-root` with a writable batch parent.

```powershell
Set-Location 'F:\Projects\ID-mRSFC-ISOI\main'
$python = 'F:\CondaEnvs\ID-mRSFC-ISOI\python.exe'
$cfgDir = Join-Path $env:TEMP ('niid-import-' + [guid]::NewGuid().ToString('N'))
@'
from pathlib import Path
import sys
import yaml

folder = Path(sys.argv[1])
folder.mkdir()
for group in ('Aseries', 'Nseries'):
    src = Path(f'configs/SeedFC_{group}_noGSR.yaml')
    cfg = yaml.safe_load(src.read_text(encoding='utf-8'))
    cfg['plugins']['source']['seedfc']['enabled'] = False
    cfg['plugins']['function']['seedfc_supplement']['enabled'] = False
    cfg['preprocess']['gsr'] = False
    (folder / f'{group}.yaml').write_text(yaml.safe_dump(cfg, sort_keys=False), encoding='utf-8')
'@ | & $python -B - "$cfgDir"
if ($LASTEXITCODE -ne 0) { throw 'Failed to prepare NIID import configs' }
$history = '..\P3_HighDimension\data\output\Batch_20261125-081715Z_SeedFC-AN-noGSR_Core-Geometry'
$a = Join-Path $history 'SeedFC-Aseries-noGSR_00w-13w_10mice_2run_b36dc65f_Geometry'
$n = Join-Path $history 'SeedFC-Nseries-noGSR_00w-13w_14mice_2run_6dbf2acc_Geometry'
$ac = Join-Path $cfgDir 'Aseries.yaml'
$nc = Join-Path $cfgDir 'Nseries.yaml'
& $python -B run.py --configs "$ac" "$nc" --start edges --import-fc "$a" --import-fc "$n" --function niid_figure --paper-config configs/niid_figure.yaml
```

## Published products

The new `Batch_…-NIID` includes the A/N series outputs, `batch_summary.json` and a batch log.

| Path inside the batch | Contents |
| --- | --- |
| `compare/results/niid_figure/` | Checksummed numeric `index.json`, effective `analysis_config.json`, `numerical_identity.json` (analysis, input/content hashes, software identity, source paths, ROI-to-network mapping and week positions), `cohort_audit.csv` and `panel_status.json`. |
| `pca_model.npz`, `pca_model.json`, `pca_loadings.csv`, `pca_scores.csv` | Frozen model center/axes, ordered edge basis, sign/fit metadata, and per-mouse/week and per-Run scores. `legacy_common` uses eligible per-Run rows and the saved full window by default. |
| `centroid_attribution.csv` | Signed PC1 centroid gap, full-edge RMS gap, and fraction of squared centroid gap along PC1. The latter is **not** the PCA explained variance ratio; both are named separately. |
| `pc1_mouse_change.csv`, `pc1_group_week.csv`, `pc1_contrast.csv`, `pc1_sensitivity.csv` | Paired change from post-injection 03w, direct N−A, counts/interval status and model/window checks. The late window (11–13w) and exploratory window (10–13w) require complete window coverage and average weeks within mouse first. |
| `pattern_change_mouse.csv`, `pattern_change_week.csv` | `1 − Pearson` against the same Run at 03w, averaged over both Run distances after computing them; unavailable distances remain NA. |
| `heterogeneity_week.csv`, `heterogeneity_leave_mouse.csv`, `run_repeatability.csv` | D: cross-Run heterogeneity, group contrast, whole-mouse deletions, same-mouse Run RMS and ordinary dispersion diagnostics, with masks and reasons. |
| `edge_mouse_change.csv`, `edge_contrast.csv`, `network_block_contrast.csv` | F: labeled raw and demeaned mouse-window changes, N−A effect sizes and pointwise exploratory intervals, two Run effects, signed concordance, and raw-edge PC1 contributions. Network blocks average unique edges within each mouse before group comparison. |
| `edge_test_family.json`, `cf_consistency.csv` | Full predeclared edge family with testing and correction disabled; exact membership and numerical C/F projection check for both windows and cohorts, and both Runs. |
| `graph_status.json`, `graph_candidates.csv`, `graph_geometry.json` | G: enabled-panel status, all raw late F candidates and exclusion reasons when F is available, and validated geometry when supplied. Includes asset hashes and explicit frame/orientation. |
| `phenotype_audit.json`, `phenotype_matches.csv`, `phenotype_association.csv` | H: enabled-panel audit; when data are usable, one row per eligible/candidate Nseries mouse and the endpoint association summary. |
| `compare/report/niid_figure/` | Combined and standalone panels for available evidence, PDF/SVG/PNG, caption/methods, `color_scales.json`, `index.json` and `manifest.json`. The manifest includes G’s exactly displayed edges and styles when drawn. |

Example of numerical reprojection (already Fisher-z; no refit):

```python
from plugins.function.niid_figure.numeric import reproject

scores = reproject(fisher_z_vectors, "<numeric directory>/pca_model.npz",
                   roi_labels=roi_labels, edge_index=edge_index)
```

A and the optional Run scores share a frozen fit on dual-Run mouse/week mean
`F_z`. B/C resample complete animal trajectories *within* groups rather than
weeks or Runs. C is the direct contrast in changes, not an inference from two
group CI bands. Intervals are exploratory and pointwise, conditional on the
frozen PCA basis. 09w is a visualization snapshot, not a validated change point.
The fixed-window cohort is a sensitivity analysis; it does not repair missing
observations. E excludes the reference from follow-up, does not impute values,
and does not average the FC vectors before calculating correlations.

D estimates the mean of normalized cross-products over unique animal pairs
from different Runs, retaining negative estimates. It requires two valid Runs
in the current week, not a 03w pair. Same-mouse Run RMS (Fisher-z) and ordinary
pair dispersion (Fisher-z²) are shown on separate axes. Whole-mouse delete-one
jackknife intervals are pointwise, with Welch–Satterthwaite combination for the
independent group contrast. Below `analysis.heterogeneity.min_jackknife_mice`
per contributing group or with degenerate variance, the available deletion
range is labeled **not a CI**. A signed estimate is not a measure of across-week
persistence or proof of biological origin. T2 supports identity weighting only.

F keeps every uniquely labeled edge on the original strict upper triangle. The
matrix mirrors each estimate for display only; its diagonal is masked. `F_z`
and the sensitivity branch subtracting each acquisition's own all-edge mean
share a zero-centered color scale. The late window drives the figure; exploratory
window results stay in tables. The tested linear identity is
`raw edge effect @ frozen PC1 loading == C window estimate`; a genuine mismatch
prevents numeric publication. Neither demeaning nor Run direction agreement is
GSR or independent replication. T2 accepts `analysis.edges.test: none` only;
it publishes no p/q values or significant-edge claims.

## G: spatial asset requirements

Supply `analysis.graph.coordinates` and `outline` paths relative to the paper
YAML (or absolute), and specify the audited `frame` and `version`. The CSV
authors must provide `roi_id,hemisphere,x,y,frame,source,version`. The JSON
must contain `reviewed: true`, `source`, `frame`, `version`, an explicit
`midline_x`, `orientation` with `left` equal to `left` or `right` and
`anterior` equal to `up` or `down`, and an `outline` array of Cartesian
`[x,y]` vertices (x rightward, y upward, simple closed polygon). The reviewer
must verify that coordinates and outline share the specified frame, laterality
and anterior direction. Record whether these are actual acquisition seeds or
ROI-centroid approximations in the source. No generic atlas, inferred
orientation, or manually transcribed placeholders qualify. The shipped paper
config deliberately supplies no assets and no minimum effect.

Lock a positive `min_abs_effect` before viewing formal edge effects. G uses the
raw **late** F slice for the displayed cohort, requires concordant signs across
both Runs, preserves the full candidate/rejection audit, and orders its eligible
edges by descending absolute effect and original edge ID. `graph_max_edges`
and `graph_width_range` control display only. G uses the F colormap and full
F range, even if F is hidden; solid/dashed lines indicate opposite signs.
Validated geometry is kept in the numeric bundle and the raw assets are not
copied into published products. Missing resources, invalid geometry or no
qualifying edge omit G without suppressing F.

## H: independent endpoint only (off by default)

Activate H only after the study team confirms an independent endpoint. Supply
an input CSV, `source` and `version`, `independent_confirmed: true`, target
`week`, `tolerance_weeks`, units and direction. Column names are mapped by
`analysis.phenotype.columns` (series, mouse ID, week, value and unit). This
version supports one frozen `late_pc1_change` feature and one Nseries endpoint,
matched by mouse and numerical acquisition week. An endpoint may not precede
late-window completion. A duplicate key rejects ambiguous source data; multiple
eligible times for a mouse are not silently resolved. Out-of-axis numeric weeks
are supported only when the saved FC week axis is verified in those units.
The optional prespecified `age` (continuous) and `batch` (categorical) column
maps use a residualized association; unusable adjustment does not fall back to
an unadjusted claim. The same mouse is the resampling unit; intervals remain
exploratory. Disabled, missing or non-estimable H produces no panel and no blank
space. Treat bundles containing matched endpoint data as study data; publish
only under the study team's data-sharing rules.

Repeated-measures phenotype models, date-to-week conversion, and formal
T4 inference/interpretation are out of scope. The separate existing GSR/noGSR
comparison is unchanged.
