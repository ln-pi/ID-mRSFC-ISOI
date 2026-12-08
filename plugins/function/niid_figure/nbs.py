"""Two-sided component-extent NBS on the late, edge-demeaned animal contrasts from F."""
import csv
from dataclasses import dataclass
from itertools import combinations
import json
from math import comb
from numbers import Integral, Real
from pathlib import Path

import numpy as np

from srcs.utils.storage import save_json


GROUPS = ("Aseries", "Nseries")
COHORTS = ("available_paired", "fixed_window")
WINDOW = "late"
SPACE = "demeaned_F_z"
INPUTS = ("edge_test_family.json", "edge_mouse_change.csv", "edge_contrast.csv")
COMPONENTS = ("component_id", "direction", "n_nodes", "extent", "p_fwer")
COMPONENT_EDGES = ("component_id", "edge", "roi_i", "roi_j", "t", "estimate")
ANIMALS = ("series", "mouse", "included", "reason", "pool_index")
EDGES = ("edge", "roi_i", "roi_j", "t", "estimate", "supra_threshold", "component_id")
NULL = ("permutation", "max_positive_extent", "max_negative_extent", "max_extent")


class DegenerateVariance(ValueError):
    """An observed or permuted statistic would be undefined or nonfinite."""


@dataclass(frozen=True)
class NBSInput:
    changes: np.ndarray
    labels: np.ndarray  # True is Nseries, indices match pool_index in animals.
    animals: tuple
    edges: tuple


def _write_csv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _matched_rows(path, cohort, columns):
    identity = ("cohort", "window", "edge_space")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not set((*identity, *columns)) <= set(fields):
            raise ValueError(f"{path.name}: missing or duplicate columns")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path.name}: malformed row {reader.line_num}")
            if tuple(row[key] for key in identity) == (cohort, WINDOW, SPACE):
                yield row


def _edge_basis(family):
    basis = family["edge_basis"]
    if not isinstance(basis, list) or len(basis) != family["n_labeled_edges"]:
        raise ValueError("F family edge basis size is invalid")
    if any(type(row["edge"]) is not int or row["edge"] != i for i, row in enumerate(basis)):
        raise ValueError("F family edge IDs are not consecutive and ordered")
    edges = tuple((row["roi_i"], row["roi_j"]) for row in basis)
    if any(not isinstance(roi, str) or not roi.strip() for pair in edges for roi in pair):
        raise ValueError("F family ROI labels must be nonempty strings")
    roi = tuple(dict.fromkeys(node for pair in edges for node in pair))
    if len(roi) < 3 or edges != tuple(combinations(roi, 2)):
        raise ValueError("F family is not a unique canonical upper-triangle basis")
    return edges


def _edge_id(row, edges):
    edge = int(row["edge"])
    if not 0 <= edge < len(edges) or edges[edge] != (row["roi_i"], row["roi_j"]):
        raise ValueError("F CSV edge ID and ROI labels do not match the canonical basis")
    return edge


def load_nbs_input(analysis, destination):
    """Read and validate F's shared ROI axis and full mouse-level inclusion audit, without writes."""
    destination = Path(destination)
    cohort = analysis["graph"]["cohort"]
    if cohort not in COHORTS:
        raise ValueError("NBS requires one declared F cohort")
    family = json.loads((destination / INPUTS[0]).read_text(encoding="utf-8-sig"))
    scope = analysis["scope"]
    if (family["windows"][WINDOW] != scope["late_window"] or family["reference_week"] != scope["baseline_week"]
            or family["fixed_weeks"] != scope["fixed_weeks"] or SPACE not in family["edge_spaces"]
            or cohort not in family["cohorts"]):
        raise ValueError("F family scope disagrees with the NBS window, cohort or edge space")
    edges = _edge_basis(family)
    if scope.get("atlas") == "FourNetworks":
        labels = {label for pair in edges for label in pair}
        if (len(labels) != 14 or len(edges) != 91
                or any(label[-2:] not in ("_L", "_R") or not label[:-2]
                       or label[:-1] + ("R" if label[-1] == "L" else "L") not in labels
                       for label in labels)):
            raise ValueError("NBS FourNetworks needs 14 uniquely paired _L/_R ROIs and all 91 canonical edges")
    mice = {}
    ordered_runs = tuple(scope["runs"])
    ids = ("edge", "roi_i", "roi_j", "run1_id", "run2_id")
    for row in _matched_rows(destination / INPUTS[1], cohort,
                             (*ids, "series", "mouse", "included", "reason", "change", "run1_change", "run2_change")):
        edge = _edge_id(row, edges)
        key = (row["series"], row["mouse"])
        if (key[0] not in GROUPS or not key[1].strip()
                or (row["run1_id"], row["run2_id"]) != ordered_runs):
            raise ValueError("F mouse table series, identity or ordered Runs disagree with NBS")
        flag = row["included"].casefold()
        if flag not in ("true", "false"):
            raise ValueError("F mouse table has a non-boolean inclusion flag")
        entry = row["reason"]
        if not entry.strip() or (entry == "included") != (flag == "true"):
            raise ValueError(f"F mouse inclusion flag and reason disagree for {key}")
        record = mice.setdefault(key, (flag, entry, {}))
        if record[:2] != (flag, entry) or edge in record[2]:
            raise ValueError(f"F mouse table has duplicate edges or nonuniform inclusion for {key}")
        texts = [row["change"], row["run1_change"], row["run2_change"]]
        if flag == "true":
            value, run1, run2 = map(float, texts)
            if not np.isfinite([value, run1, run2]).all() or not np.isclose(value, (run1 + run2)/2, atol=1e-10, rtol=1e-8):
                raise ValueError(f"F combined change is nonfinite or does not match the two Runs for {key}, edge {edge}")
        else:
            if any(text and not np.isnan(float(text)) for text in texts):
                raise ValueError(f"Excluded F mouse has a recorded change for {key}")
            value = np.nan
        record[2][edge] = value
    if {series for series, _ in mice} != set(GROUPS):
        raise ValueError("F mouse table lacks one or both declared series")
    changes, labels, animals = [], [], []
    canonical = set(range(len(edges)))
    for (series, mouse), (flag, reason, values) in sorted(mice.items()):
        if values.keys() != canonical:
            raise ValueError(f"F mouse table does not cover every canonical edge for {(series, mouse)}")
        include = flag == "true"
        animals.append(dict(series=series, mouse=mouse, included=include, reason=reason,
                            pool_index=len(changes) if include else ""))
        if include:
            changes.append([values[edge] for edge in range(len(edges))])
            labels.append(series == "Nseries")
    if len({animal["mouse"] for animal in animals}) != len(animals):
        raise ValueError("F mouse identifiers overlap across the independent series")
    x = np.asarray(changes, dtype=float).reshape(-1, len(edges))
    if not np.allclose(x.mean(axis=1), 0, atol=1e-10, rtol=0):
        raise ValueError("F edge-demeaned whole-mouse change does not have zero edge mean")
    labels = np.asarray(labels, dtype=bool)
    counts = (int((~labels).sum()), int(labels.sum()))
    estimate = x[labels].mean(axis=0) - x[~labels].mean(axis=0) if min(counts) >= scope["min_mice"] else None
    seen = set()
    for row in _matched_rows(destination / INPUTS[2], cohort, (*ids, "n_A", "n_N", "estimate")):
        edge = _edge_id(row, edges)
        if edge in seen or (row["run1_id"], row["run2_id"]) != ordered_runs:
            raise ValueError("F contrast table has duplicate edges or inconsistent ordered Runs")
        seen.add(edge)
        observed = float(row["estimate"]) if row["estimate"] else np.nan
        if ((float(row["n_A"]), float(row["n_N"])) != counts
                or (not np.isnan(observed) if estimate is None else
                    not np.isclose(observed, estimate[edge], atol=1e-10, rtol=1e-8))):
            raise ValueError("F contrast and mouse table counts/estimates disagree")
    if seen != canonical:
        raise ValueError("F contrast table does not cover every canonical edge")
    return NBSInput(x, labels, tuple(animals), edges)


def _pooled_t(changes, labels):
    n_group, a_group = changes[labels], changes[~labels]
    n, a = len(n_group), len(a_group)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        estimate = n_group.mean(axis=0) - a_group.mean(axis=0)
        variance = ((n-1)*n_group.var(axis=0, ddof=1) + (a-1)*a_group.var(axis=0, ddof=1))/(n + a - 2)
        se = np.sqrt(variance*(1/n + 1/a))
        t = np.divide(estimate, se, out=np.zeros_like(estimate), where=se > 0)
    invalid = (~np.isfinite(t) | ~np.isfinite(estimate) | ~np.isfinite(se) | ((se == 0) & (estimate != 0)))
    if invalid.any():
        raise DegenerateVariance(f"undefined pooled t at edges {np.flatnonzero(invalid).tolist()}")
    return t, estimate


def _components(edges, selected):
    """Get edge IDs within each edge-connected component, in ascending edge order."""
    parent = {}

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in selected:
        u, v = edges[i]
        parent.setdefault(u, u)
        parent.setdefault(v, v)
        parent[root(u)] = root(v)
    groups = {}
    for i in selected:
        groups.setdefault(root(edges[i][0]), []).append(int(i))
    return list(groups.values())


def _signed_components(edges, t, t0):
    return (_components(edges, np.flatnonzero(t > t0)),
            _components(edges, np.flatnonzero(t < -t0)))


def _assignment_max(changes, labels, edges, t0):
    positive, negative = _signed_components(edges, _pooled_t(changes, labels)[0], t0)
    maxima = max(map(len, positive), default=0), max(map(len, negative), default=0)
    return (*maxima, max(maxima))


def nbs_test(changes, labels, edges, *, t0, permutations, seed, exact=False):
    """Return observed edge t/effects, **all** observed components, and joint null extents.

    Exact mode is a small-design reference helper; production samples whole-mouse
    assignments independently with replacement and uses the plus-one correction.
    For either method, an undefined edge t aborts the complete test, not just that
    permutation or edge; when both the effect and pooled denominator are zero the
    edge has t=0 by convention. The tail is inclusive in component extent.
    """
    changes = np.asarray(changes, dtype=float)
    labels = np.asarray(labels)
    if (labels.ndim != 1 or labels.dtype.kind != "b" or changes.shape != (labels.size, len(edges))
            or not np.isfinite(changes).all() or min(labels.sum(), (~labels).sum()) < 2):
        raise ValueError("NBS needs finite aligned full edge vectors and two mice in each series")
    if not _positive_real(t0):
        raise ValueError("NBS t0 must be finite and positive")
    if not exact and not (_integer(permutations, 1) and _integer(seed, 0)):
        raise ValueError("NBS needs positive integer permutations and a nonnegative integer seed")
    try:
        t, estimate = _pooled_t(changes, labels)
    except DegenerateVariance as exc:
        raise DegenerateVariance(f"observed assignment: {exc}") from exc
    chosen = int(labels.sum())
    if exact:
        total = comb(labels.size, chosen)
        if total > 100_000:
            raise ValueError("Exact NBS helper is limited to 100000 assignments")
        assignments = combinations(range(labels.size), chosen)
    else:
        total = int(permutations)
        rng = np.random.Generator(np.random.PCG64(seed))
        assignments = (rng.choice(labels.size, size=chosen, replace=False) for _ in range(total))
    maxima = np.empty((total, 3), dtype=int)
    for i, assignment in enumerate(assignments):
        permuted = np.zeros(labels.size, dtype=bool)
        permuted[list(assignment)] = True
        try:
            maxima[i] = _assignment_max(changes, permuted, edges, t0)
        except DegenerateVariance as exc:
            raise DegenerateVariance(f"null assignment {i + 1}: {exc}") from exc
    components = []
    for direction, groups in zip(("positive", "negative"), _signed_components(edges, t, t0)):
        for selected in groups:
            extent = len(selected)
            exceed = int(np.count_nonzero(maxima[:, 2] >= extent))
            p_fwer = exceed/total if exact else (1 + exceed)/(1 + total)
            components.append(dict(component_id=len(components) + 1, direction=direction,
                                   n_nodes=len({n for edge in selected for n in edges[edge]}),
                                   extent=extent, p_fwer=p_fwer, edge_ids=selected))
    return t, estimate, components, maxima


def _positive_real(value):
    return isinstance(value, Real) and not isinstance(value, bool) and np.isfinite(value) and value > 0


def _integer(value, minimum):
    return isinstance(value, Integral) and not isinstance(value, bool) and value >= minimum


def compute_nbs(analysis, destination):
    """Publish a statistical and decision audit; this module never reads spatial assets."""
    destination = Path(destination)
    graph = analysis.get("graph", {})
    settings = {key: graph.get(key) for key in ("enabled", "cohort", "t0", "permutations", "seed", "alpha")}
    status = dict(schema="niid_figure_nbs_status", **settings, window=WINDOW, edge_space=SPACE,
                  n_A=None, n_N=None, n_edges=None, observed_components=0, significant_components=0,
                  permutations_completed=0)
    config = dict(schema="niid_figure_nbs_config", **settings, window=WINDOW, edge_space=SPACE,
                  reference_week=analysis.get("scope", {}).get("baseline_week"),
                  late_weeks=analysis.get("scope", {}).get("late_window"),
                  fixed_weeks=analysis.get("scope", {}).get("fixed_weeks"),
                  ordered_runs=analysis.get("scope", {}).get("runs"),
                  source_inputs=list(INPUTS), permutation_unit="whole_mouse",
                  statistic="pooled_variance_two_sample_t_N_minus_A", threshold_rule="strict_signed",
                  extent="edge_count", null_max="maximum_over_both_signs",
                  tail="inclusive_extent_plus_one_monte_carlo", rng="numpy_PCG64",
                  sampling="independent_fixed_group_size_assignments_with_replacement",
                  zero_variance="zero_effect_gives_zero_t; otherwise_abort_entire_test")
    files = {"nbs_animals.csv": (ANIMALS, []), "nbs_edges.csv": (EDGES, []),
             "nbs_components.csv": (COMPONENTS, []), "nbs_component_edges.csv": (COMPONENT_EDGES, []),
             "nbs_null_max.csv": (NULL, [])}
    output = (*files, "nbs_null_max.npz", "nbs_config.json", "nbs_status.json")
    if any((destination / name).exists() for name in output):
        raise ValueError("NBS requires a fresh destination for its audit files")
    destination.mkdir(parents=True, exist_ok=True)

    def finish(state, reason):
        status.update(status=state, reason=reason)
        for filename, (fields, rows) in files.items():
            _write_csv(destination / filename, fields, rows)
        rows = files["nbs_null_max.csv"][1]
        maxima = np.asarray([(row["max_positive_extent"], row["max_negative_extent"], row["max_extent"])
                             for row in rows], dtype=np.int64).reshape(-1, 3)
        np.savez_compressed(destination / "nbs_null_max.npz", maxima=maxima,
                            columns=np.asarray(NULL[1:]),
                            seed=np.asarray("" if settings["seed"] is None else str(settings["seed"])),
                            permutations=np.asarray("" if settings["permutations"] is None else str(settings["permutations"])))
        save_json(destination / "nbs_config.json", config)
        save_json(destination / "nbs_status.json", status)
        return status

    if graph.get("enabled") is not True:
        return finish("disabled", "analysis.graph.enabled is false")
    if not all((destination / name).is_file() for name in INPUTS):
        return finish("missing_input", "missing_nbs_f_tables")
    try:
        data = load_nbs_input(analysis, destination)
    except (ValueError, TypeError, KeyError, OSError, csv.Error) as exc:
        return finish("invalid_input", f"invalid_nbs_f_tables: {exc}")
    files["nbs_animals.csv"][1].extend(data.animals)
    n_A, n_N = int((~data.labels).sum()), int(data.labels.sum())
    status.update(n_A=n_A, n_N=n_N, n_edges=len(data.edges))
    estimate = (data.changes[data.labels].mean(axis=0) - data.changes[~data.labels].mean(axis=0)
                if min(n_A, n_N) >= analysis["scope"]["min_mice"] else [None]*len(data.edges))
    edge_audit = files["nbs_edges.csv"][1]
    edge_audit.extend(dict(edge=i, roi_i=a, roi_j=b, estimate=estimate[i])
                      for i, (a,b) in enumerate(data.edges))
    if graph.get("t0") is None:
        return finish("missing_input", "prespecified_t0_required")
    t0, alpha, permutations, seed = (graph.get(k) for k in ("t0", "alpha", "permutations", "seed"))
    if not (_positive_real(t0) and _positive_real(alpha) and alpha < 1 and _integer(permutations, 1) and _integer(seed, 0)):
        return finish("invalid_input", "NBS requires a positive finite t0, alpha in (0,1), positive permutations and nonnegative integer seed")
    if min(n_A, n_N) < max(2, analysis["scope"]["min_mice"]):
        return finish("insufficient_n", "NBS cohort has too few mice in one or both groups")
    try:
        t, estimate, components, maxima = nbs_test(data.changes, data.labels, data.edges,
                                                   t0=t0, permutations=permutations, seed=seed)
    except DegenerateVariance as exc:
        return finish("invalid_input", f"degenerate_pooled_variance: {exc}")
    for i, row in enumerate(edge_audit):
        row.update(t=t[i], estimate=estimate[i], supra_threshold=bool(abs(t[i]) > t0))
    for component in components:
        files["nbs_components.csv"][1].append({field: component[field] for field in COMPONENTS})
        for edge in component["edge_ids"]:
            row = edge_audit[edge]
            row["component_id"] = component["component_id"]
            files["nbs_component_edges.csv"][1].append({field: row[field] for field in COMPONENT_EDGES})
    files["nbs_null_max.csv"][1].extend(dict(zip(NULL, (i, *values))) for i, values in enumerate(maxima, start=1))
    significant = sum(c["p_fwer"] <= alpha for c in components)
    status.update(observed_components=len(components), significant_components=significant,
                  permutations_completed=len(maxima), minimum_p_fwer=1/(1+len(maxima)))
    if not components:
        return finish("no_significant_component", "no_supra_threshold_edges")
    if not significant:
        return finish("no_significant_component", "no_component_passed_fwer")
    return finish("ok", "")
