"""Reviewed resource validation and deterministic numeric edge eligibility for NIID G.

Frame coordinates use Cartesian plot axes (x increasing to the right, y increasing
up). Anatomical orientation and the midline must be declared by the reviewer;
there is no inferred atlas registration or substitute geometry. Eligibility uses
raw F late-window results and never adds edges to reach a display count.
"""
import csv
from hashlib import sha256
from io import StringIO
import json
from math import isfinite
from pathlib import Path

import numpy as np

from srcs.core.artifacts import write_json


COHORTS = ("available_paired", "fixed_window")
COORD_COLUMNS = ("roi_id", "hemisphere", "x", "y", "frame", "source", "version")
F_COLUMNS = ("cohort", "window", "edge_space", "edge", "roi_i", "roi_j", "estimate", "run1_estimate",
             "run2_estimate", "n_A", "n_N", "run_direction_concordant", "direction_status")
CANDIDATE_COLUMNS = (*F_COLUMNS, "abs_effect", "min_abs_effect", "eligible", "reason", "rank")
PRODUCTS = ("graph_status.json", "graph_candidates.csv", "graph_geometry.json")
GEOMETRY_SCHEMA = "niid_figure_graph_geometry"
STATUS_SCHEMA = "niid_figure_graph_status"
EPS = 1e-10  # Relative to the unitized reviewed contour, not raw coordinate units.


def _label(value):
    return isinstance(value, str) and bool(value) and value.strip() == value


def _real(value):
    try:
        return type(value) in (int, float) and isfinite(value)
    except OverflowError:
        return False


def _number(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if isfinite(number) else None


def _integer(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _bool(value):
    return {"true": True, "false": False, "1": True, "0": False}.get(value.strip().casefold())


def _read_csv(text, columns, *, exact=False):
    reader = csv.DictReader(StringIO(text, newline=""), strict=True)
    header = reader.fieldnames or []
    if (len(set(header)) != len(header) or not set(columns) <= set(header)
            or (exact and set(header) != set(columns))):
        raise ValueError(f"CSV must provide {'exactly' if exact else 'at least'} these fields: {', '.join(columns)}")
    records = list(reader)
    if any(None in row or any(value is None for value in row.values()) for row in records):
        raise ValueError("CSV records must match the header width")
    return records


def _json_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate outline JSON key: {key}")
        result[key] = value
    return result


def _basis(stores, scope):
    groups = scope["groups"]
    if list(groups) != ["Aseries", "Nseries"] or set(stores) != set(groups):
        raise ValueError("G requires the F comparison's Aseries and Nseries stores")
    roi = list(stores[groups[0]].roi_labels)
    if len(roi) < 3 or not all(_label(label) for label in roi) or len(set(roi)) != len(roi):
        raise ValueError("G requires at least three uniquely labeled ROIs")
    if scope["atlas"] == "FourNetworks":
        if (len(roi) != 14 or any(not label.endswith(("_L", "_R")) for label in roi)
                or {label[:-2] for label in roi if label.endswith("_L")}
                != {label[:-2] for label in roi if label.endswith("_R")}):
            raise ValueError("FourNetworks G requires 14 bilateral ROIs with canonical _L/_R suffixes")
    edge_index = np.asarray(np.triu_indices(len(roi), 1))
    if any(list(store.roi_labels) != roi or not np.array_equal(store.edge_index, edge_index)
           for store in stores.values()):
        raise ValueError("Saved ordered ROI labels and canonical F edge axes do not agree")
    basis = [(roi[i], roi[j]) for i, j in edge_index.T]
    return roi, basis


def _candidate(row, threshold):
    parsed = {key: row.get(key) for key in F_COLUMNS}
    for key in ("edge", "n_A", "n_N"):
        parsed[key] = _integer(parsed[key])
    for key in ("estimate", "run1_estimate", "run2_estimate"):
        parsed[key] = _number(parsed[key])
    parsed["run_direction_concordant"] = _bool(parsed["run_direction_concordant"] or "")
    estimate, run1, run2 = (parsed[key] for key in ("estimate", "run1_estimate", "run2_estimate"))
    effect = abs(estimate) if estimate is not None else None
    if None in (estimate, run1, run2):
        reason = "unestimated_f_effect"
    elif parsed["run_direction_concordant"] is not True:
        reason = "f_run_directions_not_concordant"
    elif not (min(estimate, run1, run2) > 0 or max(estimate, run1, run2) < 0):
        reason = "inconsistent_f_signs"
    elif threshold is None:
        reason = "no_positive_effect_threshold"
    elif effect < threshold:
        reason = "below_min_abs_effect"
    else:
        reason = "eligible"
    return {**parsed, "eligible": reason == "eligible", "reason": reason, "rank": None,
            "abs_effect": effect, "min_abs_effect": threshold}


def _candidates(path, basis, threshold):
    try:
        text = path.read_text(encoding="utf-8-sig")
    except OSError as exc:
        raise ValueError(f"Cannot read F late raw candidates: {exc}") from exc
    records = _read_csv(text, F_COLUMNS)
    seen, candidates, invalid = set(), [], False
    for raw in records:
        if raw["window"] != "late" or raw["edge_space"] != "F_z":
            continue
        row = _candidate(raw, threshold)
        edge, cohort = row["edge"], row["cohort"]
        key = cohort, edge
        if (cohort not in COHORTS or edge is None or not 0 <= edge < len(basis)
                or (row["roi_i"], row["roi_j"]) != basis[edge]):
            row.update(eligible=False, reason="noncanonical_f_edge")
            invalid = True
        elif key in seen:
            row.update(eligible=False, reason="duplicate_f_edge")
            invalid = True
        else:
            seen.add(key)
        candidates.append(row)
    for cohort in COHORTS:
        for edge, (roi_i, roi_j) in enumerate(basis):
            if (cohort, edge) not in seen:
                row = _candidate(dict(cohort=cohort, window="late", edge_space="F_z", edge=edge,
                                      roi_i=roi_i, roi_j=roi_j), threshold)
                row.update(eligible=False, reason="missing_canonical_f_edge")
                candidates.append(row)
                invalid = True
    if invalid:
        # Never leave anything marked selectable from an incomplete or mislabeled basis.
        for row in candidates:
            if row["eligible"]:
                row.update(eligible=False, reason="invalid_f_edge_basis")
    else:
        for cohort in COHORTS:
            eligible = [row for row in candidates if row["cohort"] == cohort and row["eligible"]]
            for rank, row in enumerate(sorted(eligible, key=lambda item: (-item["abs_effect"], item["edge"])), 1):
                row["rank"] = rank
    return candidates, invalid


def _cross(a, b, p):
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])


def _on_segment(a, b, p):
    return (abs(_cross(a, b, p)) <= EPS
            and all(min(x, y) - EPS <= q <= max(x, y) + EPS for x, y, q in zip(a, b, p)))


def _segments_cross(a, b, c, d):
    u, v, w, x = _cross(a, b, c), _cross(a, b, d), _cross(c, d, a), _cross(c, d, b)
    if ((u < -EPS and v > EPS or u > EPS and v < -EPS)
            and (w < -EPS and x > EPS or w > EPS and x < -EPS)):
        return True
    return any(_on_segment(p, q, r) for p, q, r in ((a, b, c), (a, b, d), (c, d, a), (c, d, b)))


def _inside(outline, p):
    inside = False
    for a, b in zip(outline, outline[1:]):
        if _on_segment(a, b, p):
            return True
        if (a[1] > p[1]) != (b[1] > p[1]):
            x = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
            if p[0] < x:
                inside = not inside
    return inside


def _contour(vertices):
    if (not isinstance(vertices, list) or len(vertices) < 4
            or any(not isinstance(pair, list) or len(pair) != 2 or not all(_real(z) for z in pair)
                   for pair in vertices)
            or vertices[0] != vertices[-1] or len(set(map(tuple, vertices[:-1]))) != len(vertices) - 1):
        raise ValueError("Reviewed outline requires a closed finite contour with distinct corners")
    mins = [min(axis) for axis in zip(*vertices)]
    widths = [max(axis) - origin for axis, origin in zip(zip(*vertices), mins)]
    scale = max(widths)
    if not isfinite(scale) or min(widths) <= 0:
        raise ValueError("Reviewed outline must span finite, nonzero x and y ranges")

    def norm(x, y):
        return (x - mins[0]) / scale, (y - mins[1]) / scale

    normalized = [norm(*point) for point in vertices]
    segments = list(zip(normalized, normalized[1:]))
    for i, (a, b) in enumerate(segments):
        prev = normalized[i - 1] if i else normalized[-2]
        # Adjacent edges may be collinear, but may not backtrack over one another.
        if _on_segment(a, b, prev) or _on_segment(prev, a, b):
            raise ValueError("Reviewed outline has an overlapping or degenerate segment")
        for j in range(i + 2, len(segments)):
            if i == 0 and j == len(segments) - 1:
                continue
            if _segments_cross(a, b, *segments[j]):
                raise ValueError("Reviewed outline self-intersects")
    twice_area = sum(a[0] * b[1] - a[1] * b[0] for a, b in segments)
    if abs(twice_area) <= EPS:
        raise ValueError("Reviewed outline encloses no usable area")
    return norm, normalized


def _geometry(coord_text, outline_text, roi, graph, checksums):
    asset = json.loads(outline_text, object_pairs_hook=_json_object)
    if not isinstance(asset, dict) or asset.get("reviewed") is not True:
        raise ValueError("Outline must explicitly mark this coordinate/frame pairing as reviewed: true")
    for key in ("source", "frame", "version"):
        if not _label(asset.get(key)):
            raise ValueError(f"Reviewed outline requires nonempty {key}")
    if any(asset[key] != graph.get(key) for key in ("frame", "version")):
        raise ValueError("Reviewed outline frame/version differs from analysis.graph")
    orientation = asset.get("orientation")
    if (not isinstance(orientation, dict) or not {"left", "anterior"} <= orientation.keys()
            or orientation["left"] not in ("left", "right") or orientation["anterior"] not in ("up", "down")):
        raise ValueError("Outline orientation must specify anatomical left (left/right) and anterior (up/down)")
    orientation = {key: orientation[key] for key in ("left", "anterior")}
    midline = asset.get("midline_x")
    if not _real(midline):
        raise ValueError("Reviewed outline requires a finite reviewed midline_x")
    vertices = asset.get("outline")
    norm, polygon = _contour(vertices)
    midline_scaled = norm(midline, vertices[0][1])[0]
    xs = [x for x, _ in polygon]
    if not min(xs) + EPS < midline_scaled < max(xs) - EPS:
        raise ValueError("Reviewed midline_x must cross the contour's x range")

    nodes, coords = {}, set()
    for row in _read_csv(coord_text, COORD_COLUMNS, exact=True):
        key = row["roi_id"]
        if key not in roi or key in nodes:
            raise ValueError(f"Unknown or duplicate coordinate ROI: {key!r}")
        if any(row[field] != asset[field] for field in ("frame", "version")) or not _label(row["source"]):
            raise ValueError(f"{key}: coordinate frame/version or source does not match the contract")
        h = {"l": "L", "left": "L", "r": "R", "right": "R"}.get(row["hemisphere"].casefold())
        if h is None or (key.endswith(("_L", "_R")) and key[-1] != h):
            raise ValueError(f"{key}: coordinate hemisphere does not match its saved label")
        x, y = _number(row["x"]), _number(row["y"])
        if x is None or y is None or (x, y) in coords:
            raise ValueError(f"{key}: coordinate must be finite and distinct")
        point = norm(x, y)
        if not all(isfinite(z) for z in point) or not _inside(polygon, point):
            raise ValueError(f"{key}: coordinate lies outside the reviewed outline")
        delta = point[0] - midline_scaled
        expected_left = delta < -EPS if orientation["left"] == "left" else delta > EPS
        if abs(delta) <= EPS or expected_left != (h == "L"):
            raise ValueError(f"{key}: coordinate side conflicts with the reviewed left/right orientation")
        coords.add((x, y))
        nodes[key] = dict(roi_id=key, hemisphere=h, x=x, y=y, source=row["source"])
    if set(nodes) != set(roi):
        raise ValueError(f"Coordinate asset lacks saved ROI labels: {', '.join(sorted(set(roi) - nodes.keys()))}")
    if {node["hemisphere"] for node in nodes.values()} != {"L", "R"}:
        raise ValueError("Coordinate asset must include both hemispheres")
    return dict(schema=GEOMETRY_SCHEMA, frame=asset["frame"], version=asset["version"], source=asset["source"],
                reviewed=True, orientation=orientation, midline_x=midline, outline=vertices,
                nodes=[nodes[key] for key in roi], asset_sha256=checksums)


def _asset_text(assets):
    texts, checksums, errors = {}, {}, {}
    for key in ("coordinates", "outline"):
        path = assets.get(key)
        if path is None:
            errors[key] = ("missing_input", f"No reviewed {key} resource was supplied")
            continue
        try:
            encoded = Path(path).read_bytes()
            checksums[key] = sha256(encoded).hexdigest()
            texts[key] = encoded.decode("utf-8-sig")
        except FileNotFoundError:
            errors[key] = ("missing_input", f"The configured {key} resource was not found")
        except (OSError, UnicodeError) as exc:
            errors[key] = ("invalid_input", f"Cannot read {key} as UTF-8: {exc}")
    return texts, checksums, errors


def compute_g(stores, analysis, destination, *, assets):
    """Write G eligibility/audit without mutating F; unavailable G never prevents F.

    `destination` is the new numerical staging bundle after F has run. `assets`
    supplies resolved Paths (or None); resource hashes correspond to the exact
    bytes read. Missing or invalid inputs omit G instead of fabricating geometry.
    """
    graph = analysis.get("graph", {})
    if not graph.get("enabled", False):
        return {"status": "disabled", "reason": "analysis.graph.enabled is false"}
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    if any((destination / name).exists() for name in PRODUCTS):
        raise ValueError("G can only write to a fresh numerical staging destination")

    value = graph.get("min_abs_effect")
    threshold = float(value) if _real(value) and value > 0 else None
    threshold_status = ("ok" if threshold is not None else "missing_input" if value is None else "invalid_input")
    texts, checksums, errors = _asset_text(assets)
    status = dict(schema=STATUS_SCHEMA, status="ok", reason="", min_abs_effect=threshold,
                  threshold_status=threshold_status, window="late", edge_space="F_z", frame=graph.get("frame"),
                  version=graph.get("version"), asset_sha256=checksums, geometry_status="missing_input",
                  candidate_status="missing_input", candidate_count=0, eligible_by_cohort={key: 0 for key in COHORTS})
    roi = None
    problems = []
    if threshold_status != "ok":
        problems.append((threshold_status, "Set a positive min_abs_effect before selecting G edges"))
    try:
        roi, basis = _basis(stores, analysis["scope"])
        f_path = destination / "edge_contrast.csv"
        if not f_path.is_file():
            problems.append(("missing_input", "F edge_contrast.csv is unavailable"))
        else:
            rows, invalid = _candidates(f_path, basis, threshold)
            with (destination / "graph_candidates.csv").open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, CANDIDATE_COLUMNS, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            status.update(candidate_status="invalid_input" if invalid else "ok", candidate_count=len(rows),
                          eligible_by_cohort={key: sum(row["cohort"] == key and row["eligible"] for row in rows)
                                              for key in COHORTS})
            if invalid:
                problems.append(("invalid_input", "F late raw edges do not cover the canonical basis exactly once per cohort"))
    except (ValueError, UnicodeError, csv.Error) as exc:
        status["candidate_status"] = "invalid_input"
        problems.append(("invalid_input", str(exc)))

    if errors:
        status["geometry_status"] = "invalid_input" if any(kind == "invalid_input" for kind, _ in errors.values()) else "missing_input"
        problems.extend(errors.values())
    elif roi is None:
        status["geometry_status"] = "invalid_input"
    else:
        try:
            geometry = _geometry(texts["coordinates"], texts["outline"], roi, graph, checksums)
            write_json(destination / "graph_geometry.json", geometry)
            status["geometry_status"] = "ok"
        except (ValueError, csv.Error, OverflowError) as exc:
            status["geometry_status"] = "invalid_input"
            problems.append(("invalid_input", str(exc)))
    if problems:
        status.update(status="invalid_input" if any(kind == "invalid_input" for kind, _ in problems) else "missing_input",
                      reason="; ".join(reason for _, reason in problems))
    elif not any(status["eligible_by_cohort"].values()):
        status.update(status="no_eligible_edges", reason="No raw late-window F edge passed Run concordance and the locked effect threshold")
    write_json(destination / "graph_status.json", status)
    return status
