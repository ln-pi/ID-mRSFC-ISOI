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
batch from an input source when changing analysis settings. The default paper
requests NBS for G; H remains disabled.
For style-only changes, use the read-only rerender command below. Geometry remains independently selectable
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
# Run from this repository root, with the project environment active.
$python = 'python'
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
$history = 'data/output/Batch_20261130-011656Z_SeedFC-AN-noGSR_Core-NIID'
$a = Join-Path $history 'SeedFC-Aseries-noGSR_00w-13w_10mice_2run_cd417058'
$n = Join-Path $history 'SeedFC-Nseries-noGSR_00w-13w_14mice_2run_a8945fb0'
$ac = Join-Path $cfgDir 'Aseries.yaml'
$nc = Join-Path $cfgDir 'Nseries.yaml'
& $python -B run.py --configs "$ac" "$nc" --start edges --import-fc "$a" --import-fc "$n" --function niid_figure --paper-config configs/niid_figure.yaml
```

### Run with spatial panel G

The [default paper YAML](../../../configs/niid_figure.yaml) requests A–G for
FourNetworks/noGSR. With organized SeedFC input, run from the project root:

```powershell
python run.py --configs configs/SeedFC_Aseries_noGSR.yaml configs/SeedFC_Nseries_noGSR.yaml --start seedfc --function niid_figure --paper-config configs/niid_figure.yaml
```

The same paper YAML is used in the saved-FC import example above.
It expects local `data/mask/Chamber_mask.png`, `data/SeedFC/seed_coordinates.csv`
and `data/SeedFC/chamber_outline.json` (`seedfc_chamber_px`, `v1`); they are not
included in a clean checkout. The local record traces the coordinates to Aseries
03w Run01 A25 `Seed_QC.csv` and the outline to `Chamber_mask.png`. Supply the
reviewed triple or point the YAML at an equivalent audited triple. `--dry-run`
checks the plan and first-stage input, not whether G can be drawn.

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
| `nbs_config.json`, `nbs_status.json`, `nbs_animals.csv`, `nbs_edges.csv` | G: actual NBS settings, numerical and rendering status, included/excluded animals, and full edge basis with signed effects and (when tested) pooled t statistics. No individual-edge p-values. |
| `nbs_components.csv`, `nbs_component_edges.csv`, `nbs_null_max.csv` / `nbs_null_max.npz`, `graph_geometry.json`, `graph_mask.npz` | All observed components and member edges, per-permutation positive/negative/joint maxima, the reviewed geometry, and the binary chamber mask used for background/crop when needed. |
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
persistence or proof of biological origin. Panel D uses identity-matrix weighting
(no edge reweighting).

F keeps every uniquely labeled edge on the original strict upper triangle. The
matrix mirrors each estimate for display only; its diagonal is masked. `F_z`
and the sensitivity branch subtracting each acquisition's own all-edge mean
share a zero-centered color scale. The late window drives the figure; exploratory
window results stay in tables. The tested linear identity is
`raw edge effect @ frozen PC1 loading == C window estimate`; a genuine mismatch
prevents numeric publication. Edge demeaning is not GSR, and agreement between
Runs is not independent replication. Panel F accepts only
`analysis.edges.test: none`; it reports effect estimates and exploratory
intervals. Panel G uses NBS for inference at the component level.

## G: reviewed brain-atlas assets

Supply `analysis.graph.mask`, `coordinates` and `outline` paths relative to the
paper YAML (or absolute), and specify the audited `frame` and `version` shared by
all three. `mask` is a binary chamber raster used only as the figure background
and crop; it never enters a group comparison. Its size and content must contain
the outline, and the outline must follow the mask's chamber shape after the frame's
y-up orientation is applied — this checks that the mask, outline and coordinates
share one frame instead of being flipped. The CSV must contain exactly
`roi_id,hemisphere,x,y,frame,source,version` and one row per saved ROI with
finite, distinct coordinates on or inside the outline and on the correct side
of the midline. FourNetworks requires 14 paired `_L`/`_R` ROIs. The JSON must
contain `reviewed: true`, `source`, `frame`, `version`, an explicit `midline_x`,
`orientation` with `left` equal to `left` or `right` and `anterior` equal to
`up` or `down`, and an `outline` array of Cartesian `[x,y]` vertices (x
rightward, y upward, non-self-intersecting polygon with the first vertex
repeated at the end). The reviewer must verify that coordinates and outline
share the specified frame, laterality and anterior direction. Record whether
these are actual acquisition seeds or ROI-centroid approximations in the
source. No generic atlas, inferred orientation, or manually transcribed
placeholders qualify. For an A–F run without G, set `analysis.graph.enabled: false`
and remove `G` from `render.panels` in a copy of the paper YAML.

### G: exploratory Network-Based Statistic (NBS)

Each mouse contributes one complete vector of 91 unique edges from the 14
FourNetworks ROIs. Use F's selected cohort (`analysis.graph.cohort`, matching
`render.cohort` when drawing G): subtract the mean across all edges for each
acquisition (not GSR), subtract that mouse's same-Run 03w reference, then
average 11–13w and both Runs within the mouse. No F or legacy G edge filtering.

Compute signed pooled-variance two-sample t statistics (N minus A), i.e. the
mean difference divided by `pooled_SD * sqrt(1/n_N + 1/n_A)`.
Zero effect with zero denominator gives t=0; an otherwise undefined or nonfinite
edge t in the observed or any sampled assignment invalidates the complete test
rather than removing edges/assignments. Form separate components from edges with
`t > t0` and `t < -t0`, connected through shared ROIs; extent is unique edge count.
Use 5000 synchronized draws by default, preserving cohort group sizes and drawing
whole-mouse labels uniformly (independent draws; duplicate assignments possible).
For each draw, keep the largest extent across both signs, or 0 if absent.
`p_FWER = (1 + # joint null maxima >= observed extent) / (B + 1)`; only component
inference, not single-edge corrected p-values. The initial exploratory threshold
is 2.5; lock a single threshold and the cohort before computing, do not tune them
on the outputs. See [Zalesky et al.](https://doi.org/10.1016/j.neuroimage.2010.06.041)
and [Winkler et al.](https://doi.org/10.1016/j.neuroimage.2014.01.060).

This proposal follows inspection of previous F/G, so NBS is exploratory even
when the design supports the test. There is no configuration sign-off field:
with G enabled and `t0` set, the code runs unrestricted whole-mouse label
permutations. Enable G only for designs where those permutations are valid;
turn it off if unresolved batch, litter or cluster effects, relevant
heteroscedasticity, or covariate adjustment make this test unsuitable. The code
does not determine validity from the FC values or switch to another test.

Draw every edge in every component at `p_FWER <= alpha` (default 0.05), with
separate signs and a shared zero-centered F demeaned-effect color scale, over the
binary chamber mask and reviewed outline. Color indicates the N−A change
**relative to the all-edge mean**, not raw correlation sign, strengthening or
weakening. `no_significant_component` omits G, no fallback. A passing NBS test
with missing or mismatched spatial resources still publishes its numeric
audit, records `missing_spatial_asset`, and draws no brain map. A disabled section
records `disabled`. Old YAML keys `analysis.graph.min_abs_effect`,
`analysis.graph.edge_space`, `analysis.graph.exchangeability` and `render.graph_max_edges` must be removed by migrating
to the current configuration; old candidate products need recomputation from
mouse data, not reinterpretation as NBS.

### Rerender without computing statistics

In a copy of the **same** paper YAML, edit only `render` (for example the DPI,
formats or font); keep `analysis` identical. From the project root, publish to
a new directory outside the source batch:

```powershell
python -m plugins.function.niid_figure.workflow --numeric 'data/output/<new-batch>/compare/results/niid_figure' --paper-config 'configs/niid_style.yaml' --destination 'data/output/<new-report-directory>'
```

This checks the numerical index and leaves the input batch untouched. To change
NBS threshold, permutations, assets or cohort, run a new numerical batch.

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
