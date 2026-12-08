"""Numerical products for NIID paper panels A/B/C/E, from labeled F_z stores.

No model selection uses A/N separation. PCA axes remain fixed across weeks;
bootstraps sample whole trajectories independently within series, conditional on
those axes. ``reproject`` applies a saved labeled basis without fitting.
"""
from dataclasses import dataclass
from pathlib import Path
import json

import numpy as np
import pandas as pd

from srcs.utils.edge_store import EdgeStore
from srcs.utils.storage import save_json, save_table

from ._pca import SIGN_RULE, align, fit, save_models, stability
from ._pca import reproject as reproject  # Public saved-basis API documented in the README.

COHORTS = ("available_paired", "fixed_window")
FROZEN_INTERVAL = "pointwise_percentile_conditional_frozen_pca"


@dataclass
class Series:
    mice: list[str]
    weeks: list[str]
    values: np.ndarray
    valid_runs: np.ndarray
    paired: np.ndarray
    mean_fc: np.ndarray


def _series(store, runs):
    mice = sorted(store.mice)
    order = [store.mice.index(mouse) for mouse in mice]
    indices = [store.runs.index(run) for run in runs]
    values = np.take(np.take(store.F_z, order, axis=0), indices, axis=2)
    valid_runs = np.take(np.take(store.valid_record, order, axis=0), indices, axis=2) & np.isfinite(values).all(axis=3)
    paired = valid_runs.all(axis=2)
    mean_fc = np.full((*paired.shape, values.shape[-1]), np.nan)
    mean_fc[paired] = values[paired].mean(axis=1)
    return Series(mice, list(store.weeks), values, valid_runs, paired, mean_fc)


def _indices(labels, subset):
    return [labels.index(label) for label in subset]


def _fit_input(series, groups, weeks, view="mouse_week", runs=()):
    rows, vectors = [], []
    for name in groups:
        group = series[name]
        for week in weeks:
            w = group.weeks.index(week)
            for i in np.flatnonzero(group.paired[:, w]):
                rows.append(dict(series=name, mouse=group.mice[i], week=week, view=view))
                vectors.append(group.mean_fc[i, w] if view == "mouse_week" else group.values[i, w, runs.index(view)])
    return rows, _matrix(vectors, series[groups[0]].values.shape[-1])


def _matrix(vectors, n_edges):
    return np.asarray(vectors, dtype=float).reshape(-1, n_edges)


def _legacy_input(stores, groups, configured_weeks):
    # geometry.run creates week -> Run -> saved mouse order; compare concatenates
    # first then second series. Do not sort or substitute mouse-week means here.
    rows, vectors = [], []
    for name in groups:
        store = stores[name]
        for w, week in enumerate(store.weeks):
            if configured_weeks != "all" and week not in configured_weeks:
                continue
            keep = np.flatnonzero(store.valid_record[:, w].all(axis=1))
            for r, run in enumerate(store.runs):
                for i in keep:
                    vector = store.F_z[i, w, r]
                    if not np.isfinite(vector).all():
                        raise ValueError("Legacy fit encountered a nonfinite edge vector marked valid")
                    rows.append(dict(series=name, mouse=store.mice[i], week=week, view=run))
                    vectors.append(vector)
    return rows, _matrix(vectors, stores[groups[0]].F_z.shape[-1])


def _make_models(stores, series, groups, runs, pca):
    models, descriptors = {}, {}
    primary = pca["method"]
    weeks = pca["fit_weeks"]
    mouse_rows, mouse_vectors = _fit_input(series, groups, weeks)

    def add(key, rows, vectors, fit_weeks, fit_view, *, balanced=False, demean=False):
        value, reason = fit(rows, vectors, balanced=balanced, demean=demean)
        descriptors[key] = dict(status="ok" if value else "insufficient_n", reason=reason,
                                fit_weeks=fit_weeks, fit_view=fit_view, sign_rule=SIGN_RULE)
        if value:
            models[key] = value

    for key in ("mouse_week_common", "balanced_mouse_week"):
        add(key, mouse_rows, mouse_vectors, weeks, "mouse_week", balanced=key == "balanced_mouse_week")
    legacy_weeks = pca["legacy_fit_weeks"]
    legacy_rows, legacy_vectors = _legacy_input(stores, groups, legacy_weeks)
    add("legacy_common", legacy_rows, legacy_vectors,
        list(stores[groups[0]].weeks) if legacy_weeks == "all" else legacy_weeks, "stored_run_rows")
    for run in runs:
        rows, values = _fit_input(series, groups, weeks, run, runs)
        key = f"run_specific_{run}"
        add(key, rows, values, weeks, run, balanced=primary == "balanced_mouse_week")
        if key in models and primary in models:
            align(models[key], models[primary])
            descriptors[key]["sign_rule"] = f"component-wise alignment to {primary}, then {SIGN_RULE} for orthogonal axes"
    if pca["demeaned_edges"]:
        add("demeaned_edges", mouse_rows, mouse_vectors, weeks, "mouse_week",
            balanced=primary == "balanced_mouse_week", demean=True)
    else:
        descriptors["demeaned_edges"] = dict(status="disabled", reason="analysis.pca.demeaned_edges is false")
    return models, descriptors, mouse_rows, mouse_vectors


def _score_rows(models, series, groups, runs, weeks):
    rows = []
    for key, model in models.items():
        legacy = key == "legacy_common"
        fitted = set()
        if legacy:
            # Publish old fit rows in exactly the original input order as well.
            for row, score in zip(model.fit_rows, model.fit_scores):
                fitted.add((row["series"], row["mouse"], row["week"], row["view"]))
                rows.append(dict(model=key, **row, pc1=score[0], pc2=score[1]))
        for group_id in groups:
            group = series[group_id]
            ix = _indices(group.weeks, weeks)
            values = {"mouse_week": group.mean_fc[:, ix], **{
                run: np.where(group.paired[:, ix, None], group.values[:, ix, r], np.nan)
                for r, run in enumerate(runs)}}
            for view, vectors in values.items():
                scores = model.project(vectors)
                output_weeks = weeks
                if legacy:
                    # Legacy outputs remain directly comparable across the full fit window.
                    output_weeks = list(dict.fromkeys([*weeks, *(row["week"] for row in model.fit_rows)]))
                    if output_weeks != weeks:
                        wi = _indices(group.weeks, output_weeks)
                        old = group.mean_fc[:, wi] if view == "mouse_week" else np.where(
                            group.paired[:, wi, None], group.values[:, wi, runs.index(view)], np.nan)
                        scores = model.project(old)
                for w, week in enumerate(output_weeks):
                    for i, mouse in enumerate(group.mice):
                        score = scores[i, w]
                        if (group_id, mouse, week, view) not in fitted and np.isfinite(score).all():
                            rows.append(dict(model=key, view=view, series=group_id, mouse=mouse, week=week,
                                             pc1=score[0], pc2=score[1]))
    return rows


def _interval(values, inference):
    finite = values[np.isfinite(values)]
    if len(finite) < inference["min_valid"] or not len(finite):
        return np.nan, np.nan, len(finite)
    alpha = (1 - inference["level"]) / 2
    low, high = np.quantile(finite, [alpha, 1 - alpha])
    return low, high, len(finite)


def _draws(series, groups, inference):
    seeds = np.random.SeedSequence(inference["seed"]).spawn(len(groups))
    return {key: (np.random.default_rng(seed).integers(len(series[key].mice),
                     size=(inference["repeats"], len(series[key].mice))) if series[key].mice else
                  np.empty((inference["repeats"], 0), dtype=int)) for key, seed in zip(groups, seeds)}


def _statistics(values, draws, minimum):
    """Use one draw matrix for all weeks; NaN marks unavailable trajectories."""
    values = np.asarray(values, dtype=float)
    n = np.isfinite(values).sum(axis=0)
    estimate = np.divide(np.nansum(values, axis=0), n,
        out=np.full(np.shape(n), np.nan), where=n >= minimum)
    sample = values[draws]
    n_draw = np.isfinite(sample).sum(axis=1)
    distribution = np.divide(np.nansum(sample, axis=1), n_draw,
        out=np.full(n_draw.shape, np.nan), where=(n_draw >= minimum) & (n >= minimum))
    return estimate, n, distribution


def _summary(estimate, distribution, inference, *, structural=False, frozen=True):
    interval = FROZEN_INTERVAL if frozen else "pointwise_percentile"
    if structural:
        return dict(estimate=estimate, low=np.nan, high=np.nan, valid_repeats=0, invalid_repeats=0,
                    status="structural_zero" if np.isfinite(estimate) else "insufficient_n",
                    interval_type="not_applicable_reference", interval_level=np.nan)
    low, high, count = _interval(distribution, inference)
    status = ("insufficient_n" if not np.isfinite(estimate) else
              "ok" if np.isfinite(low) else "insufficient_bootstrap")
    return dict(estimate=estimate, low=low, high=high, valid_repeats=count,
                invalid_repeats=inference["repeats"] - count, status=status,
                interval_type=interval, interval_level=inference["level"])


def _change(group, weeks, baseline, model=None, view="mouse_week", runs=()):
    u = group.weeks.index(baseline)
    wi = _indices(group.weeks, weeks)
    values = group.mean_fc if view == "mouse_week" else group.values[:, :, runs.index(view)]
    if model:
        scores = model.project(values)[..., 0]
    else:
        # Each valid row has a complete edge axis; unavailable rows are masked below.
        scores = values.mean(axis=-1)
    return (scores[:, wi] - scores[:, u, None]), scores[:, wi]


def _audit_row(panel, cohort, series, mouse, week, reason, *, window=""):
    return dict(panel=panel, cohort=cohort, series=series, mouse=mouse, week=week,
                included=not reason, reason=reason or "included", window=window)


def _inclusion(group, scope, model_available, series_id):
    weeks, baseline = scope["weeks"], scope["baseline_week"]
    wi = _indices(group.weeks, weeks)
    u = group.weeks.index(baseline)
    fi = _indices(group.weeks, scope["fixed_weeks"])
    current = group.paired[:, wi]
    base = group.paired[:, u]
    fixed = group.paired[:, fi].all(axis=1)
    # Test before centering; an exactly constant vector may acquire rounding residuals.
    pattern = np.ptp(np.where(group.valid_runs[..., None], group.values, 0), axis=-1) > 0
    pattern_viable = (pattern & group.valid_runs).all(axis=2)
    masks, audit = {}, []
    for cohort in COHORTS:
        restrict = cohort == "fixed_window"
        a = current & (fixed[:, None] if restrict else True) & model_available
        bc = a & base[:, None]
        e = current & base[:, None] & pattern_viable[:, wi] & pattern_viable[:, u, None]
        if restrict:
            e &= (fixed & pattern_viable[:, fi].all(axis=1))[:, None]
        e[:, weeks.index(baseline)] = False
        masks[cohort] = {"A": a, "B": bc, "C": bc, "E": e,
                         "paired": current & base[:, None] & (fixed[:, None] if restrict else True)}
        for j, week in enumerate(weeks):
            for i, mouse in enumerate(group.mice):
                reason = ("current_requires_both_runs" if not current[i, j] else
                          "incomplete_fixed_window" if restrict and not fixed[i] else "")
                a_reason = reason or ("pca_unavailable" if not model_available else "")
                bc_reason = a_reason or ("reference_requires_both_runs" if not base[i] else "")
                e_reason = ("reference_self_comparison" if week == baseline else reason or
                            ("reference_requires_both_runs" if not base[i] else
                             "constant_reference_pattern" if not pattern_viable[i, u] else
                             "constant_current_pattern" if not pattern_viable[i, wi[j]] else
                             "constant_fixed_window_pattern" if restrict and not pattern_viable[i, fi].all() else ""))
                for panel, why in (("A", a_reason), ("B", bc_reason), ("C", bc_reason), ("E", e_reason)):
                    audit.append(_audit_row(panel, cohort, series_id, mouse, week, why))
    return masks, audit


def _centroids(model, key, series, groups, scope, masks):
    rows = []
    left, right = groups
    for cohort in COHORTS:
        for week_index, week in enumerate(scope["weeks"]):
            means, counts = [], []
            for name in groups:
                group = series[name]
                w = group.weeks.index(week)
                # Centroid estimates always use the same current-week dual-Run animals as A.
                eligible = masks[name][cohort]["A"][:, week_index]
                vectors = group.mean_fc[eligible, w]
                if model.demean and len(vectors):
                    vectors = vectors - vectors.mean(axis=1, keepdims=True)
                counts.append(len(vectors))
                means.append(vectors.mean(axis=0) if len(vectors) else None)
            estimate = min(counts) >= scope["min_mice"]
            g = means[groups.index(right)] - means[groups.index(left)] if estimate else np.full(model.mean.size, np.nan)
            signed = g @ model.components[0]
            energy = g @ g
            rows.append(dict(model=key, cohort=cohort, week=week, n_A=counts[0], n_N=counts[1],
                             pc1_gap=signed, full_edge_rms=np.sqrt(np.mean(g ** 2)),
                             pc1_fraction=min(1., float(signed ** 2 / energy)) if energy > 0 else np.nan,
                             explained_variance_ratio_pc1=model.explained_variance_ratio[0],
                             edge_space="demeaned_F_z" if model.demean else "F_z",
                             status="ok" if estimate else "insufficient_n"))
    return rows


def _comparison_rows(values, series, groups, scope, inference, draws, model_key, view, cohort, *, mode,
                     windows=False, audit=None):
    weeks, baseline, minimum = scope["weeks"], scope["baseline_week"], scope["min_mice"]
    a, n = groups
    stats = {name: _statistics(values[name], draws[name], minimum) for name in groups}
    group_week, contrast = [], []
    for w, week in enumerate(weeks):
        structural = week == baseline
        for name in groups:
            point, count, samples = stats[name]
            group_week.append(dict(cohort=cohort, series=name, week=week, n=count[w],
                **_summary(point[w], samples[:, w], inference, structural=structural, frozen=mode != "edge_mean")))
        p_a, n_a, draws_a = stats[a]
        p_n, n_n, draws_n = stats[n]
        contrast.append(dict(cohort=cohort, week=week, n_A=n_a[w], n_N=n_n[w],
            **_summary(p_n[w] - p_a[w], draws_n[:, w] - draws_a[:, w], inference,
                       structural=structural, frozen=mode != "edge_mean")))
    window_rows = []
    if windows:
        for name, field in (("late", "late_window"), ("exploratory", "exploratory_window")):
            window = scope[field]
            if not window:
                continue
            ix = _indices(weeks, window)
            members, estimates = {}, {}
            for group_id in groups:
                sub = values[group_id][:, ix]
                keep = np.isfinite(sub).all(axis=1)
                members[group_id] = [mouse for mouse, yes in zip(series[group_id].mice, keep) if yes]
                scores = np.full(len(keep), np.nan)
                scores[keep] = sub[keep].mean(axis=1)
                estimates[group_id] = _statistics(scores, draws[group_id], minimum)
                if audit is not None:
                    audit.extend(_audit_row("C", cohort, group_id, mouse, "", "" if yes else "incomplete_window",
                                            window=name) for mouse, yes in zip(series[group_id].mice, keep))
            point_a, count_a, dist_a = estimates[a]
            point_n, count_n, dist_n = estimates[n]
            window_rows.append(dict(sensitivity="window", model=model_key, view=view, cohort=cohort,
                window=name, weeks=json.dumps(window), mice_A=json.dumps(members[a]), mice_N=json.dumps(members[n]),
                n_A=count_a, n_N=count_n, **_summary(point_n-point_a, dist_n-dist_a, inference,
                                                       frozen=mode != "edge_mean")))
    return group_week, contrast, window_rows


def _pattern(group, scope):
    weeks = _indices(group.weeks, scope["weeks"])
    baseline = group.weeks.index(scope["baseline_week"])
    current = group.values[:, weeks]
    base = group.values[:, baseline, None]

    def unit(vectors):
        finite = np.isfinite(vectors).all(axis=-1) & (np.ptp(vectors, axis=-1) > 0)
        clean = np.where(finite[..., None], vectors, 0.)
        centered = clean - clean.mean(axis=-1, keepdims=True)
        scale = np.abs(centered).max(axis=-1, keepdims=True)
        scaled = np.divide(centered, scale, out=np.zeros_like(centered), where=scale > 0)
        length = np.linalg.norm(scaled, axis=-1, keepdims=True)
        normalized = np.divide(scaled, length, out=np.full_like(scaled, np.nan), where=length > 0)
        return normalized

    available = group.valid_runs[:, weeks] & group.valid_runs[:, baseline, None]
    distance = 1 - np.clip(np.sum(unit(current) * unit(base), axis=-1), -1, 1)
    rms = np.sqrt(np.mean((current - base) ** 2, axis=-1))
    return np.where(available, distance, np.nan), np.where(available, rms, np.nan)


def _pattern_outputs(series, groups, scope, masks, inference, draws):
    mice_rows, week_rows = [], []
    minimum = scope["min_mice"]
    for name in groups:
        group = series[name]
        distance, rms = _pattern(group, scope)
        for cohort in COHORTS:
            eligible = masks[name][cohort]["E"]
            primary = np.where(eligible, distance.mean(axis=-1), np.nan)
            alternate = np.where(eligible, rms.mean(axis=-1), np.nan)
            est, count, sampled = _statistics(primary, draws[name], minimum)
            rms_est, _, rms_sampled = _statistics(alternate, draws[name], minimum)
            for w, week in enumerate(scope["weeks"]):
                if week == scope["baseline_week"]:
                    continue
                rms_low, rms_high, rms_repeats = _interval(rms_sampled[:, w], inference)
                week_rows.append(dict(cohort=cohort, series=name, week=week, n=count[w],
                    **_summary(est[w], sampled[:, w], inference, frozen=False), rms_estimate=rms_est[w],
                    rms_low=rms_low, rms_high=rms_high, rms_valid_repeats=rms_repeats))
                for i, mouse in enumerate(group.mice):
                    mice_rows.append(dict(cohort=cohort, series=name, mouse=mouse, week=week,
                        change=primary[i, w], distance=primary[i, w], rms=alternate[i, w], **{
                        f"distance_{run}": distance[i, w, r] for r, run in enumerate(scope["runs"])}, **{
                        f"rms_{run}": rms[i, w, r] for r, run in enumerate(scope["runs"])}))
    return mice_rows, week_rows


def _loo(rows, vectors, series, groups, scope, pca, reference, masks):
    result = []
    for name in groups:
        group = series[name]
        for i, mouse in enumerate(group.mice):
            keep = np.array([(row["series"], row["mouse"]) != (name, mouse) for row in rows])
            if keep.all():
                result.append(dict(sensitivity="leave_one_out_axis", series=name, mouse=mouse, model=pca["method"],
                                   status="not_in_fit", reason="no eligible rows for this mouse in fit window"))
                continue
            model, reason = fit([row for row, yes in zip(rows, keep) if yes], vectors[keep],
                                balanced=pca["method"] == "balanced_mouse_week")
            if model is None:
                result.append(dict(sensitivity="leave_one_out_axis", series=name, mouse=mouse, model=pca["method"],
                                   status="insufficient_n", reason=reason))
                continue
            diagnostics = align(model, reference)
            change, _ = _change(group, scope["weeks"], scope["baseline_week"], model)
            selected = masks[name]["available_paired"]["B"][i]
            result.append(dict(sensitivity="leave_one_out_axis", series=name, mouse=mouse, model=pca["method"],
                               status="ok", n_fit_rows=len(model.fit_rows), **diagnostics))
            for j, week in enumerate(scope["weeks"]):
                if selected[j] and np.isfinite(change[i, j]):
                    result.append(dict(sensitivity="leave_one_out_projected_change", series=name, mouse=mouse,
                        model=pca["method"], view="mouse_week", cohort="available_paired", week=week,
                        estimate=change[i, j], status="ok", **diagnostics))
            for window_name, config in (("late", "late_window"), ("exploratory", "exploratory_window")):
                if not scope[config]:
                    continue
                jx = _indices(scope["weeks"], scope[config])
                estimates, counts = [], []
                for group_id in groups:
                    change, _ = _change(series[group_id], scope["weeks"], scope["baseline_week"], model)
                    eligible = masks[group_id]["available_paired"]["B"][:, jx].all(axis=1)
                    if group_id == name:
                        eligible[i] = False
                    counts.append(int(eligible.sum()))
                    estimates.append(change[eligible][:, jx].mean() if counts[-1] >= scope["min_mice"] else np.nan)
                result.append(dict(sensitivity="leave_one_out_training_window_contrast", series=name, mouse=mouse,
                    model=pca["method"], view="mouse_week", cohort="available_paired", window=window_name,
                    estimate=estimates[1]-estimates[0], n_A=counts[0], n_N=counts[1],
                    status="ok" if np.isfinite(estimates).all() else "insufficient_n", **diagnostics))
    return result


COMMON = ("estimate", "low", "high", "status", "interval_type", "interval_level", "valid_repeats", "invalid_repeats")
TABLES = {
    "pca_scores": ("model", "view", "series", "mouse", "week", "pc1", "pc2"),
    "pca_loadings": ("model", "component", "edge", "roi_i", "roi_j", "loading"),
    "centroid_attribution": ("model", "cohort", "week", "n_A", "n_N", "pc1_gap", "full_edge_rms",
                             "pc1_fraction", "explained_variance_ratio_pc1", "edge_space", "status"),
    "pc1_mouse_change": ("cohort", "series", "mouse", "week", "change"),
    "pc1_group_week": ("cohort", "series", "week", *COMMON, "n"),
    "pc1_contrast": ("cohort", "week", *COMMON, "n_A", "n_N"),
    "pc1_sensitivity": ("sensitivity", "model", "view", "cohort", "series", "mouse", "week", "window",
                        "weeks", *COMMON, "n", "n_A", "n_N", "mice_A", "mice_N", "reason", "n_fit_rows",
                        "pc1_abs_cosine", "pc2_abs_cosine", "subspace_min_cosine", "subspace_max_angle_deg"),
    "pattern_change_mouse": ("cohort", "series", "mouse", "week", "change", "distance", "rms"),
    "pattern_change_week": ("cohort", "series", "week", *COMMON, "n", "rms_estimate", "rms_low", "rms_high",
                            "rms_valid_repeats"),
    "cohort_audit": ("panel", "cohort", "series", "mouse", "week", "included", "reason", "window"),
}


def _panel_status(series, groups, scope, model, masks, primary_groups, primary_contrast, pattern_week):
    cohort = "available_paired"
    minimum = scope["min_mice"]
    a = model is not None and np.any(np.logical_and.reduce([
        masks[name][cohort]["A"].sum(axis=0) >= minimum for name in groups]))
    b = any(r["cohort"] == cohort and np.isfinite(r["estimate"]) and r["week"] != scope["baseline_week"]
            for r in primary_groups)
    c = any(r["cohort"] == cohort and np.isfinite(r["estimate"]) and r["week"] != scope["baseline_week"]
            for r in primary_contrast)
    e = any(r["cohort"] == cohort and np.isfinite(r["estimate"]) for r in pattern_week)
    panels = {panel: dict(status="ok" if ok else "insufficient_n", reason="" if ok else reason,
                         eligible_cohorts=list(COHORTS)) for panel, ok, reason in (
        ("A", a, "no primary basis or no week meeting the minimum mouse count in both groups"),
        ("B", b, "no non-reference week meeting the minimum mouse count"),
        ("C", c, "no non-reference week meeting the minimum mouse count in both groups"),
        ("E", e, "no non-reference week meeting the minimum mouse count with two nonconstant Run pairs"))}
    panels["E"]["reference"] = "not_an_observation_same_record"
    panels["B"]["reference"] = panels["C"]["reference"] = "structural_zero_not_inference"
    return panels


def compute(stores: dict[str, EdgeStore], analysis: dict, destination: Path, *, week_positions=None) -> None:
    """Write A/B/C/E tables to the workflow's staging directory without changing inputs."""
    scope, pca, inference = (analysis[key] for key in ("scope", "pca", "inference"))
    groups, weeks, runs = (scope[key] for key in ("groups", "weeks", "runs"))
    primary = pca["method"]
    reference_store = stores[groups[0]]
    roi_labels, edge_index = list(reference_store.roi_labels), np.asarray(reference_store.edge_index)
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    series = {name: _series(stores[name], runs) for name in groups}
    models, descriptors, fit_rows, fit_values = _make_models(stores, series, groups, runs, pca)
    model = models.get(primary)
    positions = dict(week_positions) if week_positions is not None else {week: int(week[:-1]) for week in weeks}
    save_models(destination, models, descriptors, primary, roi_labels, edge_index, positions,
                pca["near_degenerate_threshold"])
    mask = {}
    audit = []
    for name in groups:
        mask[name], included = _inclusion(series[name], scope, model is not None, name)
        audit.extend(included)
    draws = _draws(series, groups, inference)
    scores = _score_rows(models, series, groups, runs, weeks)
    loadings = [dict(model=key, component=k+1, edge=e, roi_i=roi_labels[i], roi_j=roi_labels[j], loading=value)
                for key, item in models.items() for k, vector in enumerate(item.components)
                for e, (i, j, value) in enumerate(zip(*edge_index, vector))]
    centroid = _centroids(model, primary, series, groups, scope, mask) if model else []
    primary_mouse, primary_week, primary_contrast, sensitivity = [], [], [], []
    for key, variant in models.items():
        if key != primary and key != "legacy_common" and model is not None:
            sensitivity.append(dict(sensitivity="axis_stability", model=key, status="ok", **stability(variant, model)))
        if key == "demeaned_edges" and model is not None:
            centroid.extend(_centroids(variant, key, series, groups, scope, mask))
    if pca["leave_one_out"] and model:
        sensitivity.extend(_loo(fit_rows, fit_values, series, groups, scope, pca, model, mask))
    for cohort in COHORTS:
        for key, variant, view in [
                (primary, model, "mouse_week"),
                *((primary, model, run) for run in runs if model is not None),
                *((name, value, "mouse_week") for name, value in models.items()
                  if name not in (primary, "legacy_common") and not name.startswith("run_specific_")),
                *((f"run_specific_{run}", models[f"run_specific_{run}"], run) for run in runs
                  if f"run_specific_{run}" in models),
                ("full_edge_mean", None, "mouse_week")]:
            main = key == primary and view == "mouse_week"
            mode = "edge_mean" if key == "full_edge_mean" else "pc1"
            values = {}
            for group_id in groups:
                group = series[group_id]
                change, absolute = _change(group, weeks, scope["baseline_week"], variant, view, runs)
                eligible = mask[group_id][cohort]["paired" if mode == "edge_mean" else "B"]
                values[group_id] = np.where(eligible, change, np.nan)
                if main:
                    for i, j in zip(*np.where(np.isfinite(values[group_id]))):
                        primary_mouse.append(dict(cohort=cohort, series=group_id, mouse=group.mice[i],
                                                  week=weeks[j], change=values[group_id][i, j]))
                if mode == "edge_mean" and model and cohort == "available_paired":
                    wi = _indices(group.weeks, weeks)
                    pc = model.project(group.mean_fc[:, wi])[..., 0]
                    for j, week in enumerate(weeks):
                        complete = np.isfinite(absolute[:, j]) & np.isfinite(pc[:, j])
                        a, b = absolute[complete, j], pc[complete, j]
                        enough = len(a) >= scope["min_mice"] and len(a) > 1 and np.ptp(a) > 0 and np.ptp(b) > 0
                        sensitivity.append(dict(sensitivity="edge_mean_vs_pc1_pearson", model=primary,
                            view="mouse_week", cohort=cohort, series=group_id, week=week, n=len(a),
                            estimate=np.corrcoef(a, b)[0, 1] if enough else np.nan,
                            status="ok" if enough else "undefined"))
            week_rows, contrast, windows = _comparison_rows(values, series, groups, scope, inference,
                draws, key, view, cohort, mode=mode, windows=True, audit=audit if main else None)
            if main:
                primary_week.extend(week_rows)
                primary_contrast.extend(contrast)
            else:
                sensitivity.extend(dict(row, sensitivity="weekly_group", model=key, view=view) for row in week_rows)
                sensitivity.extend(dict(row, sensitivity="weekly_contrast", model=key, view=view) for row in contrast)
            sensitivity.extend(windows)
    pattern_mice, pattern_week = _pattern_outputs(series, groups, scope, mask, inference, draws)
    tables = dict(pca_scores=scores, pca_loadings=loadings, centroid_attribution=centroid,
                  pc1_mouse_change=primary_mouse, pc1_group_week=primary_week, pc1_contrast=primary_contrast,
                  pc1_sensitivity=sensitivity, pattern_change_mouse=pattern_mice, pattern_change_week=pattern_week,
                  cohort_audit=audit)
    run_fields = tuple(f"{metric}_{run}" for metric in ("distance", "rms") for run in runs)
    for name, table in tables.items():
        fields = TABLES[name] + (run_fields if name == "pattern_change_mouse" else ())
        save_table(destination / f"{name}.csv", pd.DataFrame(table, columns=fields), index=False)
    save_json(destination / "panel_status.json", dict(schema="niid_figure_panel_status",
        panels=_panel_status(series, groups, scope, model, mask, primary_week, primary_contrast, pattern_week),
        sensitivities={"gsr": {"status": "not_supported", "reason": "no paired GSR branch in the T1 input contract"}},
        bootstrap=dict(unit="mouse_trajectory_within_series", within_draw_minimum=scope["min_mice"], **inference)))
