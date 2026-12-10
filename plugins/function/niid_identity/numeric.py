"""Within-series FC identification and paired FC pattern-change diagnostics."""

import csv
import json
from pathlib import Path

import numpy as np


MEAN_RUNS = "mean_runs"
KEYS = ("series", "match_type", "cohort", "query_week", "reference_week", "query_run", "reference_run")
MATCH = ("mouse", "self_r", "highest_other_r", "highest_other_ids", "margin", "rank", "top_ids",
         "evaluated", "hit", "reason", "n_candidates", "n_finite_candidates")
ROSTER = ("mouse", "query_eligible", "reference_eligible", "query_reason", "reference_reason",
          "row_included", "column_included", "reference_truth_available", "evaluated", "reason")
SUMMARY = ("hits", "n", "rate", "n_queries", "n_candidates", "n_configured")
DISTANCE = ("series", "mouse", "week", "distance", "run1_distance", "run2_distance", "reason")


def _validate(stores, analysis):
    groups = list(analysis["groups"])
    if groups != ["Aseries", "Nseries"] or set(stores) != set(groups):
        raise ValueError("NIID identity requires independent Aseries and Nseries EdgeStores")
    weeks, runs = list(analysis["weeks"]), list(analysis["runs"])
    if not weeks or weeks[0] != analysis["reference_week"] or len(set(weeks)) != len(weeks):
        raise ValueError("NIID identity weeks must be unique and start with reference_week")
    if len(runs) != 2 or len(set(runs)) != 2:
        raise ValueError("NIID identity requires two distinct ordered Runs")
    if analysis["primary_candidates"] != "fixed_reference":
        raise ValueError("NIID identity primary candidates must be fixed_reference")
    tolerance = analysis["tie_tolerance"]
    if isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)) or not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("NIID identity tie_tolerance must be finite and nonnegative")
    roi = list(stores[groups[0]].roi_labels)
    if len(roi) < 3 or len(set(roi)) != len(roi):
        raise ValueError("NIID identity requires at least three distinct ROI labels")
    edge_index = np.asarray(np.triu_indices(len(roi), k=1))
    saved_weeks = list(stores[groups[0]].weeks)
    if len(set(saved_weeks)) != len(saved_weeks) or weeks != [week for week in saved_weeks if week in weeks]:
        raise ValueError("NIID identity configured weeks must be an ordered subset of the saved weeks")
    for series in groups:
        store = stores[series]
        if store.metadata.get("atlas") != analysis["atlas"] or list(store.roi_labels) != roi or not np.array_equal(store.edge_index, edge_index):
            raise ValueError(f"{series}: NIID identity requires the same ordered ROI labels and canonical edge index")
        if list(store.weeks) != saved_weeks or list(store.runs) != runs:
            raise ValueError(f"{series}: NIID identity requires identical ordered saved weeks and Runs")
        mice = list(store.mice)
        shape = (len(mice), len(saved_weeks), len(runs))
        if (not mice or len(set(mice)) != len(mice) or any(not isinstance(mouse, str) or not mouse for mouse in mice)
                or store.F_z.shape != (*shape, edge_index.shape[1]) or store.valid_record.shape != shape
                or store.valid_record.dtype.kind != "b" or store.invalid_reason.shape != shape):
            raise ValueError(f"{series}: invalid EdgeStore dimensions, mouse IDs, or validity mask")
    return groups, weeks, runs, [saved_weeks.index(w) for w in weeks], float(tolerance)


def _normalize(values, valid):
    """Return Pearson unit vectors; preserve full rows and mark invalid/flat rows."""
    finite = valid & np.isfinite(values).all(axis=-1)
    clean = np.where(finite[..., None], values, 0.)
    # Scale before centering to avoid overflow on malformed/extreme edge values.
    scale = np.max(np.abs(clean), axis=-1, keepdims=True)
    scaled = np.divide(clean, scale, out=np.zeros_like(clean), where=scale > 0)
    centered = scaled - scaled.mean(axis=-1, keepdims=True)
    length = np.linalg.norm(centered, axis=-1, keepdims=True)
    usable = finite & (np.ptp(scaled, axis=-1) > 0) & (length[..., 0] > 0)
    unit = np.divide(centered, length, out=np.full_like(centered, np.nan), where=usable[..., None])
    return unit, usable, finite


def _run_views(store, week_ids):
    values = np.asarray(store.F_z[:, week_ids], dtype=float)
    valid = store.valid_record[:, week_ids]
    run_unit, run_ok, run_finite = _normalize(values, valid)
    saved_reason = np.asarray(store.invalid_reason[:, week_ids], dtype=str)
    run_reason = np.where(~valid, np.where(saved_reason == "", "invalid_record", saved_reason),
                          np.where(~run_finite, "nonfinite_edge_vector", np.where(~run_ok, "constant_edge_vector", "")))
    # Average Fisher-z edge values before computing Pearson, not the two Pearson coefficients.
    paired = run_finite.all(axis=-1)
    safe = np.where(run_finite[..., None], values, 0.)
    mean_unit, mean_ok, _ = _normalize(safe[:, :, 0, :] / 2 + safe[:, :, 1, :] / 2, paired)
    mean_reason = np.full(mean_ok.shape, "", dtype=object)
    for i, j in np.argwhere(~mean_ok):
        if paired[i, j]:
            mean_reason[i, j] = "constant_mean_edge_vector"
        else:
            mean_reason[i, j] = "; ".join(f"{run}: {run_reason[i, j, r]}" for r, run in enumerate(store.runs)
                                           if not run_finite[i, j, r])
    return run_unit, run_ok, run_reason, mean_unit, mean_ok, mean_reason


def _distances(series, mice, weeks, runs, unit, valid, reasons):
    rows, summary = [], []
    values = 1 - np.clip(np.sum(unit[:, 1:] * unit[:, :1], axis=-1), -1., 1.)
    for j, week in enumerate(weeks[1:], start=1):
        keep = valid[:, 0].all(axis=-1) & valid[:, j].all(axis=-1)
        means = values[keep, j - 1].mean(axis=-1)
        summary.append(dict(series=series, week=week, n=len(means), estimate=float(means.mean()) if len(means) else None))
        for i, mouse in enumerate(mice):
            detail = "; ".join(f"{kind}/{run}: {reasons[i, k, r]}"
                               for kind, k in (("reference", 0), ("query", j))
                               for r, run in enumerate(runs) if not valid[i, k, r])
            pair = values[i, j - 1]
            rows.append(dict(series=series, mouse=mouse, week=week, distance=float(pair.mean()) if keep[i] else None,
                             run1_distance=float(pair[0]) if np.isfinite(pair[0]) else None,
                             run2_distance=float(pair[1]) if np.isfinite(pair[1]) else None, reason=detail))
    return rows, summary


def _ids(ids):
    return json.dumps(ids, ensure_ascii=False, separators=(",", ":"))


def _match(key, mice, q_unit, ref_unit, query_ok, ref_ok, query_reason, ref_reason,
           keep_rows, keep_columns, tolerance, arrays, index):
    rows_i, cols_i = np.flatnonzero(keep_rows), np.flatnonzero(keep_columns)
    row_ids, column_ids = [mice[i] for i in rows_i], [mice[i] for i in cols_i]
    scores = q_unit[rows_i] @ ref_unit[cols_i].T
    matrix = np.where(np.isfinite(scores), np.clip(scores, -1., 1.), np.nan)
    npz_key = f"matrix_{len(index):04d}"
    arrays[npz_key] = matrix
    index.append(dict(key, npz_key=npz_key, row_ids=row_ids, column_ids=column_ids))
    row_lookup = dict(zip(row_ids, matrix))
    column_lookup = {mouse: i for i, mouse in enumerate(column_ids)}
    matches, audits = [], []
    for i, mouse in enumerate(mice):
        match = dict(key, mouse=mouse, self_r=None, highest_other_r=None, highest_other_ids="[]", margin=None,
                     rank=None, top_ids="[]", evaluated=False, hit=None, reason="", n_candidates=len(column_ids),
                     n_finite_candidates=0)
        truth = mouse in column_lookup
        if mouse not in row_lookup:
            match["reason"] = ("query_unavailable" if not query_ok[i] else "reference_unavailable"
                               if not ref_ok[i] else "not_in_candidate_intersection")
        else:
            scores = row_lookup[mouse]
            finite = np.isfinite(scores)
            finite_scores = scores[finite]
            candidates = [(column_ids[j], float(scores[j])) for j in np.flatnonzero(finite)]
            match["n_finite_candidates"] = len(candidates)
            own = float(scores[column_lookup[mouse]]) if truth else np.nan
            estimable_self = np.isfinite(own)
            if candidates:
                top = float(finite_scores.max())
                top_ids = [name for name, score in candidates if abs(score - top) <= tolerance]
                match["top_ids"] = _ids(top_ids)
                others = [(name, score) for name, score in candidates if name != mouse]
                if others:
                    highest = max(score for _, score in others)
                    match.update(highest_other_r=highest, highest_other_ids=_ids(
                        [name for name, score in others if abs(score - highest) <= tolerance]))
                if estimable_self:
                    match.update(self_r=own, rank=1 + int(np.count_nonzero(finite_scores - own > tolerance)))
            if not len(scores):
                match["reason"] = "no_candidates"
            elif not candidates:
                match["reason"] = "no_finite_candidates"
            elif not truth:
                match["reason"] = "reference_truth_unavailable"
            elif not estimable_self:
                match["reason"] = "nonfinite_self_r"
            elif len(candidates) < 2:
                match["reason"] = "no_other_candidate"
            else:
                match.update(evaluated=True, hit=top_ids == [mouse], margin=own - highest)
        matches.append(match)
        audits.append(dict(key, mouse=mouse, query_eligible=bool(query_ok[i]), reference_eligible=bool(ref_ok[i]),
                           query_reason=str(query_reason[i]), reference_reason=str(ref_reason[i]),
                           row_included=bool(keep_rows[i]), column_included=bool(keep_columns[i]),
                           reference_truth_available=truth, evaluated=match["evaluated"], reason=match["reason"]))
    n = sum(row["evaluated"] for row in matches)
    hits = sum(row["hit"] is True for row in matches)
    return matches, audits, dict(key, hits=hits, n=n, rate=hits / n if n else None, n_queries=len(row_ids),
                                 n_candidates=len(column_ids), n_configured=len(mice))


def _write_csv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compute(stores, analysis, destination):
    """Write numerical identity products; inputs are read-only and never pooled."""
    groups, weeks, runs, week_ids, tolerance = _validate(stores, analysis)
    arrays, index, audit, matches, weekly, distance, distance_week = {}, [], [], [], [], [], []
    for series in groups:
        store = stores[series]
        mice = list(store.mice)
        run_unit, run_ok, run_reason, mean_unit, mean_ok, mean_reason = _run_views(store, week_ids)
        dr, dw = _distances(series, mice, weeks, runs, run_unit, run_ok, run_reason)
        distance.extend(dr)
        distance_week.extend(dw)

        def add(match_type, cohort, w, r, s, q_unit, ref_unit, qok, rok, qr, rr, rows, columns):
            key = dict(zip(KEYS, (series, match_type, cohort, weeks[w], weeks[w if match_type == "same_week" else 0], r, s)))
            mr, ar, wr = _match(key, mice, q_unit, ref_unit, qok, rok, qr, rr, rows, columns, tolerance, arrays, index)
            matches.extend(mr)
            audit.extend(ar)
            weekly.append(wr)

        for w in range(len(weeks)):
            common = run_ok[:, w].all(axis=-1)
            for q, r in ((0, 1), (1, 0)):
                add("same_week", "paired_runs", w, runs[q], runs[r], run_unit[:, w, q], run_unit[:, w, r],
                    run_ok[:, w, q], run_ok[:, w, r], run_reason[:, w, q], run_reason[:, w, r], common, common)
            if w == 0:
                continue
            qok, rok = mean_ok[:, w], mean_ok[:, 0]
            common = qok & rok
            for cohort, rows, cols in (("fixed_reference", qok, rok), ("weekly_intersection", common, common)):
                add("cross_week", cohort, w, MEAN_RUNS, MEAN_RUNS, mean_unit[:, w], mean_unit[:, 0], qok, rok,
                    mean_reason[:, w], mean_reason[:, 0], rows, cols)

    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    for name, columns, rows in (("pattern_change_mouse", DISTANCE, distance),
                                ("pattern_change_week", ("series", "week", "n", "estimate"), distance_week),
                                ("matches", (*KEYS, *MATCH), matches),
                                ("weekly_summary", (*KEYS, *SUMMARY), weekly),
                                ("roster_audit", (*KEYS, *ROSTER), audit)):
        _write_csv(destination / f"{name}.csv", columns, rows)
    np.savez_compressed(destination / "matrices.npz", **arrays)
    (destination / "matrix_index.json").write_text(json.dumps(index, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
