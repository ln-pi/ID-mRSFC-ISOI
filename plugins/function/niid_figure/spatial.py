"""Publish reviewed spatial geometry for the NIID G network-based statistic.

Geometry is independent of inference and never changes which effects are tested.
Frame coordinates use Cartesian axes (x right, y up); anatomical orientation and
midline must be declared by the reviewer, not inferred.
"""
import csv
from hashlib import sha256
from io import StringIO
import json
from math import isfinite
from pathlib import Path

import numpy as np

from srcs.core.artifacts import write_json


COORD_COLUMNS = ("roi_id", "hemisphere", "x", "y", "frame", "source", "version")
GEOMETRY_NAME = "graph_geometry.json"
MASK_NAME = "graph_mask.npz"
GEOMETRY_SCHEMA = "niid_figure_graph_geometry"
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


def _read_coordinates(text):
    reader = csv.DictReader(StringIO(text, newline=""), strict=True)
    header = reader.fieldnames or []
    if len(header) != len(COORD_COLUMNS) or set(header) != set(COORD_COLUMNS):
        raise ValueError(f"CSV must provide exactly these fields: {', '.join(COORD_COLUMNS)}")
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
    return roi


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


def _mask_array(encoded, vertices, shape_note):
    """Decode the binary chamber raster and confirm it shares the outline frame."""
    from io import BytesIO

    import matplotlib.image as mpimg
    from matplotlib.path import Path as Polygon

    if not encoded.startswith(b"\x89PNG\r\n\x1a\n"):
        raise ValueError("Chamber mask must be a PNG raster")
    try:
        image = mpimg.imread(BytesIO(encoded), format="png")
    except (ValueError, OSError, SyntaxError) as exc:
        raise ValueError(f"Cannot decode chamber mask PNG: {exc}") from exc
    alpha = None
    if image.ndim == 3:
        channels = image.shape[-1]
        if channels in (2, 4):
            alpha = image[..., -1]
        image = image[..., :3].mean(axis=-1) if channels >= 3 else image[..., 0]
    if image.ndim != 2 or min(image.shape) < 2:
        raise ValueError("Chamber mask must decode to a two-dimensional raster")
    chamber = image > .5
    if alpha is not None:
        chamber &= alpha > .5
    if not chamber.any():
        raise ValueError("Chamber mask contains no positive chamber area")
    height, width = chamber.shape
    points = np.asarray(vertices, dtype=float)
    xs, ys = points[:, 0], points[:, 1]
    if xs.min() < 0 or xs.max() > width or ys.min() < 0 or ys.max() > height:
        raise ValueError("Chamber mask size does not contain the reviewed outline")
    rows, cols = np.mgrid[0:height, 0:width]
    # The raster row axis descends while the reviewed frame has y increasing upward.
    sample = np.c_[cols.ravel() + .5, (height - .5 - rows).ravel()]
    polygon = Polygon(points).contains_points(sample).reshape(height, width)
    union = int(np.count_nonzero(polygon | chamber))
    iou = np.count_nonzero(polygon & chamber) / union if union else 0.
    if iou < .9:
        raise ValueError(f"Chamber mask shape does not match the reviewed outline ({shape_note}); "
                         f"overlap fraction {iou:.3f}")
    return chamber


def _geometry(coord_text, outline_text, roi, graph, checksums, mask_encoded):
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
    for row in _read_coordinates(coord_text):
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
    chamber = _mask_array(mask_encoded, vertices, f"{graph.get('frame')} / {graph.get('version')}")
    mask = dict(sha256=checksums["mask"], height=int(chamber.shape[0]), width=int(chamber.shape[1]),
                frame=asset["frame"], version=asset["version"], chamber_pixels=int(chamber.sum()))
    return dict(schema=GEOMETRY_SCHEMA, frame=asset["frame"], version=asset["version"], source=asset["source"],
                reviewed=True, orientation=orientation, midline_x=midline, outline=vertices,
                nodes=[nodes[key] for key in roi], asset_sha256=checksums, mask=mask), chamber


def _asset_bytes(assets):
    blobs, checksums, errors = {}, {}, {}
    for key in ("mask", "coordinates", "outline"):
        path = assets.get(key)
        if path is None:
            errors[key] = f"No reviewed {key} resource was supplied"
            continue
        try:
            encoded = Path(path).read_bytes()
            checksums[key] = sha256(encoded).hexdigest()
            blobs[key] = encoded
        except FileNotFoundError:
            errors[key] = f"The configured {key} resource was not found"
        except (OSError, UnicodeError) as exc:
            errors[key] = f"Cannot read {key}: {exc}"
    texts = {}
    try:
        for key in ("coordinates", "outline"):
            if key in blobs:
                texts[key] = blobs[key].decode("utf-8-sig")
    except UnicodeError as exc:
        errors["text"] = f"Coordinate/outline resources must be UTF-8: {exc}"
    return texts, blobs.get("mask"), checksums, errors


def compute_g(stores, analysis, destination, *, assets):
    """Publish NBS inference first, then attempt to attach the reviewed spatial frame."""
    from .nbs import compute_nbs

    destination = Path(destination)
    status_path = destination / "nbs_status.json"
    geometry_path = destination / GEOMETRY_NAME
    mask_path = destination / MASK_NAME
    if any(path.exists() or path.is_symlink() for path in (status_path, geometry_path, mask_path)):
        raise ValueError("G can only write to a fresh numerical staging destination")
    status = dict(compute_nbs(analysis, destination))
    if status["status"] != "ok":
        status.update(render_status="not_applicable", render_reason=f"NBS status: {status['status']}")
    else:
        texts, mask_bytes, checksums, errors = _asset_bytes(assets)
        status["asset_sha256"] = checksums
        try:
            roi = _basis(stores, analysis["scope"])
            if errors:
                raise ValueError("; ".join(errors.values()))
            geometry, chamber = _geometry(texts["coordinates"], texts["outline"], roi,
                                          analysis["graph"], checksums, mask_bytes)
        except (ValueError, csv.Error, OverflowError, OSError) as exc:
            status.update(render_status="missing_spatial_asset", render_reason=str(exc))
        else:
            np.savez_compressed(mask_path, mask=chamber, frame=np.asarray(geometry["frame"]),
                                version=np.asarray(geometry["version"]),
                                sha256=np.asarray(geometry["mask"]["sha256"]))
            write_json(geometry_path, geometry)
            status.update(render_status="ok", render_reason="", geometry_path=GEOMETRY_NAME,
                          mask_path=MASK_NAME)
    write_json(status_path, status)
    return status
