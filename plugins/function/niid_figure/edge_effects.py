"""Panel F: descriptive mouse-level window contrasts for FC edges and network blocks."""
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np
import pandas as pd

from srcs.utils.storage import load_arrays, save_json, save_table

from ._pca import SCHEMA as PCA_SCHEMA
from .numeric import COHORTS, _draws, _series, _statistics, _summary

EDGE_SPACES = ("F_z", "demeaned_F_z")
CF_ATOL = 1e-10
CF_RTOL = 1e-8


def _validate_inputs(stores, scope, network_mapping):
    groups = scope["groups"]
    if list(groups) != ["Aseries", "Nseries"] or set(stores) != set(groups):
        raise ValueError("F requires the independent Aseries/Nseries stores (N minus A)")
    baseline = scope["baseline_week"]
    runs = list(scope["runs"])
    if len(runs) != 2 or len(set(runs)) != 2:
        raise ValueError("F requires exactly two distinct ordered Runs")
    weeks = list(scope["weeks"])
    if not weeks or weeks[0] != baseline or len(set(weeks)) != len(weeks):
        raise ValueError("F requires a unique week axis starting at the reference")
    fixed = list(scope["fixed_weeks"])
    if not fixed or fixed[0] != baseline or fixed != [w for w in weeks if w in fixed]:
        raise ValueError("F fixed_weeks must be an ordered subset including the reference")
    windows = {"late": list(scope["late_window"])}
    if scope["exploratory_window"]:
        windows["exploratory"] = list(scope["exploratory_window"])
    if any(not window or baseline in window or window != [w for w in weeks if w in window]
           for window in windows.values()):
        raise ValueError("F windows must be nonempty ordered follow-up subsets")

    a = stores[groups[0]]
    roi = list(a.roi_labels)
    if len(roi) < 3 or len(set(roi)) != len(roi) or any(not isinstance(label, str) or not label for label in roi):
        raise ValueError("F requires distinct labeled ROIs")
    tri = np.asarray(np.triu_indices(len(roi), 1))
    if not isinstance(network_mapping, dict) or any(not isinstance(network_mapping.get(label), str)
            or not network_mapping[label].strip() for label in roi):
        raise ValueError("F requires a saved network mapping covering every ROI")
    saved_weeks = list(a.weeks)
    if (len(set(saved_weeks)) != len(saved_weeks) or weeks != [w for w in saved_weeks if w in weeks]):
        raise ValueError("F analysis weeks do not match the ordered acquisition week axis")
    for key in groups:
        store = stores[key]
        if list(store.roi_labels) != roi or not np.array_equal(store.edge_index, tri):
            raise ValueError(f"{key}: F requires identical ordered ROI labels and canonical upper-triangle edges")
        if list(store.weeks) != saved_weeks or list(store.runs) != runs:
            raise ValueError(f"{key}: F requires identical ordered acquisition weeks and Runs")
        mice = list(store.mice)
        shape = (len(mice), len(saved_weeks), len(runs))
        if (len(set(mice)) != len(mice) or not mice or store.F_z.shape != (*shape, tri.shape[1])
                or store.valid_record.shape != shape or store.valid_record.dtype.kind != "b"):
            raise ValueError(f"{key}: invalid labeled F_z/valid_record axes or duplicate mice")
    networks = [network_mapping[label] for label in roi]
    return windows, roi, tri, networks


def _delta(group, window, scope, cohort, space):
    """Compute per-Run window means of baseline-paired vectors on whole-mouse records."""
    reference = group.weeks.index(scope["baseline_week"])
    ix = [group.weeks.index(week) for week in window]
    fixed = [group.weeks.index(week) for week in scope["fixed_weeks"]]
    valid_ref = group.paired[:, reference]
    valid_window = group.paired[:, ix].all(axis=1)
    valid_fixed = group.paired[:, fixed].all(axis=1) if cohort == "fixed_window" else np.ones_like(valid_ref)
    keep = valid_ref & valid_window & valid_fixed
    reasons = np.select([~valid_ref, ~valid_window, ~valid_fixed],
                        ["missing_reference_run_or_edge", "incomplete_window_run_or_edge", "incomplete_fixed_window"],
                        default="included")
    values = group.values[keep]
    if space == "demeaned_F_z":
        # Work on each acquisition's full ordered edge vector (not per network or per group).
        # Mask invalid Run records outside the window before centering to avoid inf/NaN arithmetic.
        values = np.where(group.valid_runs[keep, ..., None], values, np.nan)
        values = values - values.mean(axis=-1, keepdims=True)
    result = np.full((len(group.mice), group.values.shape[2], group.values.shape[3]), np.nan)
    result[keep] = (values[:, ix] - values[:, reference, None]).mean(axis=1)
    return result, keep, reasons


def _block_indices(tri, networks):
    network_order = list(dict.fromkeys(networks))
    rank = {name: i for i, name in enumerate(network_order)}
    pairs = dict((pair, []) for pair in combinations_with_replacement(network_order, 2))
    for edge, (i, j) in enumerate(zip(*tri)):
        pair = tuple(sorted((networks[i], networks[j]), key=rank.__getitem__))
        pairs[pair].append(edge)
    return {pair: index for pair, index in pairs.items() if index}


def _contrasts(values, draws, minimum, inference, tolerance):
    # values: mouse × [combined, Run01, Run02] × edge/block. Every group uses the
    # same sampled animal indices across all of its edges, blocks, windows and spaces.
    a, n = (_statistics(values[key], draws[key], minimum) for key in ("Aseries", "Nseries"))
    (mean_a, count_a, samples_a), (mean_n, count_n, samples_n) = a, n
    estimate = mean_n - mean_a
    samples = samples_n - samples_a
    rows = []
    for k in range(estimate.shape[-1]):
        effect1, effect2 = estimate[1:, k]
        concordant = None
        if not np.isfinite([effect1, effect2]).all():
            status = "insufficient_n"
        elif min(abs(effect1), abs(effect2)) <= tolerance:
            status = "below_tolerance"
            concordant = False
        elif np.signbit(effect1) != np.signbit(effect2):
            status = "opposite"
            concordant = False
        else:
            status = "same_negative" if effect1 < 0 else "same_positive"
            concordant = True
        row = dict(mean_A=mean_a[0, k], mean_N=mean_n[0, k], n_A=count_a[0, k], n_N=count_n[0, k],
                   direction_status=status, run_direction_concordant=concordant, direction_tolerance=tolerance,
                   **_summary(estimate[0, k], samples[:, 0, k], inference, frozen=False))
        for r in (1, 2):
            interval = _summary(estimate[r, k], samples[:, r, k], inference, frozen=False)
            for field in ("estimate", "low", "high", "valid_repeats", "invalid_repeats"):
                row[f"run{r}_{field}"] = interval[field]
        rows.append(row)
    return rows, estimate


def _load_pc1(destination, primary, roi, tri):
    path = destination / "pca_model.npz"
    if not path.is_file():
        return None, "unavailable", "no_frozen_basis"
    try:
        metadata, arrays = load_arrays(path, PCA_SCHEMA)
        if (metadata["primary_model"] != primary or str(arrays["primary_model"].item()) != primary
                or metadata["roi_labels"] != roi or arrays["roi_labels"].tolist() != roi
                or not np.array_equal(arrays["edge_index"], tri)):
            return None, "fail", "frozen_basis_identity_mismatch"
        if metadata["models"].get(primary, {}).get("status") != "ok":
            return None, "unavailable", "no_frozen_primary_axis"
        if metadata["models"][primary].get("preprocess") != "center_features_only":
            return None, "fail", "unexpected_frozen_basis_preprocessing"
        components = arrays["components"]
        if (components.shape != (2, tri.shape[1]) or not np.isfinite(components).all()
                or not np.isclose(np.linalg.norm(components[0]), 1)):
            return None, "fail", "invalid_frozen_basis"
        return components[0], "ok", ""
    except (KeyError, OSError, TypeError, ValueError):
        return None, "fail", "invalid_frozen_basis"


def _c_windows(destination, primary):
    path = destination / "pc1_sensitivity.csv"
    if not path.is_file():
        return None
    table = pd.read_csv(path, dtype=str, keep_default_na=False)
    if not {"sensitivity", "model", "view", "cohort", "window", "weeks", "estimate", "n_A", "n_N",
            "mice_A", "mice_N"} <= set(table):
        raise ValueError("Incomplete C window table")
    return table[(table.sensitivity == "window") & (table.model == primary)]


def _check_cf(cohort, label, weeks, views, members, primary, loading, basis_status, basis_reason, c_windows, effects):
    rows = []
    for i, view in enumerate(views):
        effect = effects[i]
        dot = float(effect @ loading) if loading is not None and np.isfinite(effect).all() else np.nan
        row = dict(cohort=cohort, window=label, view=view, edge_space="F_z", model=primary,
                   weeks=json.dumps(weeks), n_A=len(members["Aseries"]), n_N=len(members["Nseries"]),
                   mice_A=json.dumps(members["Aseries"]), mice_N=json.dumps(members["Nseries"]),
                   edge_dot_pc1=dot, c_estimate=np.nan, difference=np.nan, atol=CF_ATOL, rtol=CF_RTOL,
                   status=basis_status, reason=basis_reason)
        if basis_status == "ok":
            if c_windows is None:
                row.update(status="fail", reason="missing_c_window_table")
            else:
                matched = c_windows[(c_windows.cohort == cohort) & (c_windows.window == label) & (c_windows.view == view)]
                if len(matched) != 1:
                    row.update(status="fail", reason="nonunique_c_window_row" if len(matched) else "missing_c_window_row")
                else:
                    c = matched.iloc[0]
                    try:
                        c_effect = float(c.estimate) if c.estimate else np.nan
                        row["c_estimate"] = c_effect
                        same = (json.loads(c.weeks) == weeks and float(c.n_A) == row["n_A"]
                                and float(c.n_N) == row["n_N"] and sorted(json.loads(c.mice_A)) == members["Aseries"]
                                and sorted(json.loads(c.mice_N)) == members["Nseries"])
                        if not same:
                            row.update(status="fail", reason="c_f_window_or_membership_mismatch")
                        elif not np.isfinite(dot) or not np.isfinite(c_effect):
                            row.update(status="unavailable" if np.isnan(dot) and np.isnan(c_effect) else "fail",
                                       reason="insufficient_n" if np.isnan(dot) and np.isnan(c_effect) else "c_f_estimability_mismatch")
                        else:
                            equal = bool(np.isclose(dot, c_effect, rtol=CF_RTOL, atol=CF_ATOL))
                            row.update(status="pass" if equal else "fail", difference=dot - c_effect,
                                       reason="" if equal else "c_f_projection_mismatch")
                    except (json.JSONDecodeError, TypeError, ValueError):
                        row.update(status="fail", reason="invalid_c_window_row")
        rows.append(row)
    return rows


def compute_f(stores, analysis, destination, *, network_mapping):
    """Write Panel F tables to a new numeric bundle; call after computing Panel C.

    Run directions are internal concordance, not independent replication. C/F
    consistency uses the frozen raw-F_z primary basis in all three projections,
    matching C by window and exact animal membership rather than just counts.
    Demeaning is diagnostic, not GSR, and is not attributed to the raw C axis.
    """
    config = analysis.get("edges", {"enabled": False})
    if not config["enabled"]:
        return {"status": "disabled", "reason": "analysis.edges.enabled is false"}
    if config["test"] != "none":
        raise ValueError("Panel F T2 supports test: none only; no p-values or multiplicity correction")
    tolerance = config["direction_tolerance"]
    if (isinstance(tolerance, bool) or not isinstance(tolerance, (int, float))
            or not np.isfinite(tolerance) or tolerance < 0):
        raise ValueError("F direction_tolerance must be finite and nonnegative")
    scope, inference = analysis["scope"], analysis["inference"]
    groups, runs, minimum = scope["groups"], scope["runs"], scope["min_mice"]
    windows, roi, tri, networks = _validate_inputs(stores, scope, network_mapping)
    series = {key: _series(stores[key], runs) for key in groups}
    draws = _draws(series, groups, inference)
    blocks = _block_indices(tri, networks)
    edges = [dict(edge=k, roi_i=roi[i], roi_j=roi[j], network_i=networks[i], network_j=networks[j])
             for k, (i, j) in enumerate(zip(*tri))]
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    primary = analysis["pca"]["method"]
    loading, basis_status, basis_reason = _load_pc1(destination, primary, roi, tri)
    try:
        c_windows = _c_windows(destination, primary)
    except (OSError, ValueError):
        c_windows = None
        if basis_status == "ok":
            basis_status, basis_reason = "fail", "invalid_c_window_table"
    mouse_rows, edge_rows, block_rows, cf_rows = [], [], [], []
    for cohort in COHORTS:
        for label, weeks in windows.items():
            for space in EDGE_SPACES:
                prefix = dict(cohort=cohort, window=label, edge_space=space, run1_id=runs[0], run2_id=runs[1])
                values, members = {}, {}
                for key in groups:
                    delta, keep, reasons = _delta(series[key], weeks, scope, cohort, space)
                    combined = delta.mean(axis=1)
                    values[key] = np.concatenate((combined[:, None], delta), axis=1)
                    members[key] = [mouse for mouse, yes in zip(series[key].mice, keep) if yes]
                    for i, mouse in enumerate(series[key].mice):
                        mouse_rows.extend(dict(prefix, **edge, series=key, mouse=mouse, included=bool(keep[i]),
                                               reason=reasons[i], change=combined[i, k], run1_change=delta[i, 0, k],
                                               run2_change=delta[i, 1, k]) for k, edge in enumerate(edges))
                summary, effects = _contrasts(values, draws, minimum, inference, tolerance)
                raw = space == "F_z"
                if raw:
                    check = _check_cf(cohort, label, weeks, ("mouse_week", *runs), members, primary, loading,
                                      basis_status, basis_reason, c_windows, effects)
                    cf_rows.extend(check)
                for k, (edge, stats) in enumerate(zip(edges, summary)):
                    coefficient = loading[k] if raw and loading is not None else np.nan
                    edge_rows.append(dict(prefix, **edge, **stats, pc1_loading=coefficient,
                                          pc1_contribution=coefficient * stats["estimate"],
                                          cf_status=check[0]["status"] if raw else "not_applicable"))
                # Average each mouse's unique edges in each block before applying the same contrast and draws.
                block_values = {key: np.stack([value[..., ix].mean(axis=-1) for ix in blocks.values()], axis=-1)
                                for key, value in values.items()}
                block_summary, _ = _contrasts(block_values, draws, minimum, inference, tolerance)
                block_rows.extend(dict(prefix, **stats, network_i=pair[0], network_j=pair[1], n_edges=len(blocks[pair]))
                                  for pair, stats in zip(blocks, block_summary))
    for filename, rows in (("edge_mouse_change", mouse_rows), ("edge_contrast", edge_rows),
                           ("network_block_contrast", block_rows), ("cf_consistency", cf_rows)):
        save_table(destination / f"{filename}.csv", pd.DataFrame(rows), index=False)
    save_json(destination / "edge_test_family.json", dict(
        schema="niid_figure_edge_test_family", status="disabled", test="none", correction="none",
        p_values_computed=False, q_values_computed=False,
        hypothesis_family=dict(status="not_tested", primary_window="late", primary_edge_space="F_z",
                               primary_cohort="available_paired", edge_ids=list(range(len(edges))),
                               unestimated_edges_retained=True, network_blocks_tested=False),
        reason="No edge or block tests are implemented in T2. Report signed effects and exploratory intervals only.",
        n_labeled_edges=len(edges), edge_basis=edges, windows=windows, cohorts=list(COHORTS),
        network_blocks=[dict(network_i=pair[0], network_j=pair[1], edge_indices=ix) for pair, ix in blocks.items()],
        reference_week=scope["baseline_week"], fixed_weeks=scope["fixed_weeks"], edge_spaces=list(EDGE_SPACES),
        direction_tolerance=tolerance, units="Fisher-z", contrast="mean_N(mouse_delta) - mean_A(mouse_delta)",
        bootstrap=dict(inference, unit="whole_mouse_within_series", shared_across="windows, cohorts, edges, blocks, Runs and spaces",
                       min_mice_observed_and_per_draw=minimum, semantics="exploratory_pointwise_percentile"),
    ))
    late_estimable = any(np.isfinite(row["estimate"]) for row in edge_rows if row["window"] == "late"
                         and row["edge_space"] == "F_z")
    failed = next((row for row in cf_rows if row["status"] == "fail"), None)
    if failed:
        raise ValueError(f"Panel F C/F consistency failed for {failed['cohort']}/{failed['window']}/{failed['view']}: "
                         f"{failed['reason']} (F dot={failed['edge_dot_pc1']!r}, C={failed['c_estimate']!r})")
    cf_statuses = {row["status"] for row in cf_rows}
    return dict(status="ok" if late_estimable else "insufficient_n",
                reason="" if late_estimable else "late window lacks the minimum dual-Run paired mice in one or both groups",
                consistency_status="pass" if cf_statuses == {"pass"} else
                "partial" if "pass" in cf_statuses else "unavailable")
