"""Frozen, labeled PCA models for the NIID figure numerical core."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from sklearn.decomposition import PCA

from srcs.utils.storage import load_arrays, save_arrays, save_json

SCHEMA = "niid_figure_pca"
SIGN_RULE = "positive largest absolute loading; first edge in case of tie"


@dataclass
class Model:
    mean: np.ndarray
    components: np.ndarray
    explained_variance: np.ndarray
    explained_variance_ratio: np.ndarray
    fit_scores: np.ndarray
    fit_rows: list[dict]
    weights: np.ndarray
    demean: bool = False
    weighted: bool = False

    def project(self, vectors):
        return _project(vectors, self.mean, self.components, self.demean)

    def flip(self, signs):
        self.components *= signs[:, None]
        self.fit_scores *= signs


def _project(vectors, mean, components, demean):
    vectors = np.asarray(vectors, dtype=float)
    if vectors.ndim == 0 or vectors.shape[-1] != mean.size:
        raise ValueError("Expected an input vector or array with the saved F_z edge axis last")
    flat = vectors.reshape(-1, mean.size)
    valid = np.isfinite(flat).all(axis=1)
    values = flat[valid]
    if demean:
        values = values - values.mean(axis=1, keepdims=True)
    scores = np.full((flat.shape[0], components.shape[0]), np.nan)
    scores[valid] = (values - mean) @ components.T
    return scores.reshape(*vectors.shape[:-1], components.shape[0])


def fit(rows, vectors, *, balanced=False, demean=False):
    """Use sklearn full SVD (unweighted), or SVD of sqrt(weight)-scaled rows."""
    if len(rows) < 2 or vectors.shape[1] < 2:
        return None, "fewer than two fit rows or edges"
    x = vectors - vectors.mean(axis=1, keepdims=True) if demean else vectors
    if not np.any(np.ptp(x, axis=0)):
        return None, "no variation across fit rows"
    weights = np.ones(len(rows), dtype=float)
    if balanced:
        counts = {}
        for row in rows:
            key = (row["series"], row["week"])
            counts[key] = counts.get(key, 0) + 1
        weights = np.array([1 / counts[row["series"], row["week"]] for row in rows])
    weights /= weights.sum()
    if balanced:
        mean = weights @ x
        centered = x - mean
        _, singular, right = np.linalg.svd(centered * np.sqrt(weights[:, None]), full_matrices=False)
        components = right[:2].copy()
        energy = singular ** 2
        variance = energy[:2] / (1 - weights @ weights)
        ratio = energy[:2] / energy.sum()
        scores = centered @ components.T
    else:
        fitted = PCA(n_components=2, svd_solver="full")
        scores = fitted.fit_transform(np.ascontiguousarray(x))
        mean = fitted.mean_
        components = fitted.components_.copy()
        variance = fitted.explained_variance_
        ratio = fitted.explained_variance_ratio_
    fit_model = Model(mean, components, variance, ratio, scores, rows, weights, demean, balanced)
    indices = np.abs(components).argmax(axis=1)
    signs = np.where(components[np.arange(2), indices] < 0, -1.0, 1.0)
    fit_model.flip(signs)
    return fit_model, ""


def align(model, reference):
    """Align signs by component number; never rotate or swap components."""
    dots = np.sum(model.components * reference.components, axis=1)
    model.flip(np.where(dots < 0, -1.0, 1.0))
    return stability(model, reference)


def stability(model, reference):
    cosine = np.clip(np.abs(np.sum(model.components * reference.components, axis=1)), 0, 1)
    singular = np.clip(np.linalg.svd(reference.components @ model.components.T, compute_uv=False), 0, 1)
    return dict(pc1_abs_cosine=float(cosine[0]), pc2_abs_cosine=float(cosine[1]),
                subspace_min_cosine=float(singular[-1]),
                subspace_max_angle_deg=float(np.degrees(np.arccos(singular[-1]))))


def save_models(destination, models, descriptors, primary, roi_labels, edge_index, positions, threshold):
    metadata = dict(schema=SCHEMA, primary_model=primary, roi_labels=list(roi_labels),
                    edge_index=edge_index.tolist(), input_scale="F_z", edge_scaling="none",
                    week_positions=positions, near_degenerate_threshold=threshold, models={})
    arrays = dict(roi_labels=np.asarray(roi_labels, dtype=str), edge_index=edge_index,
                  primary_model=np.asarray(primary))
    if primary not in models:
        arrays.update(mean=np.empty(0), components=np.empty((0, edge_index.shape[1])),
                      explained_variance=np.empty(0), explained_variance_ratio=np.empty(0),
                      fit_weights=np.empty(0))
    for key, descriptor in descriptors.items():
        model = models.get(key)
        if model is None:
            metadata["models"][key] = descriptor
            continue
        values = dict(mean=model.mean, components=model.components,
                      explained_variance=model.explained_variance,
                      explained_variance_ratio=model.explained_variance_ratio, fit_weights=model.weights)
        arrays.update({f"{key}__{name}": array for name, array in values.items()})
        if key == primary:
            arrays.update(values)
        variance = model.explained_variance
        gap = float((variance[0] - variance[1]) / variance[0])
        metadata["models"][key] = dict(descriptor, status="ok", reason="", n_rows=len(model.fit_rows),
            fit_rows=[{**row, "weight": float(weight)} for row, weight in zip(model.fit_rows, model.weights)],
            weight_rule="equal total per nonempty series/week" if model.weighted else "equal per row",
            preprocess="demean_each_edge_vector" if model.demean else "center_features_only",
            explained_variance=variance.tolist(), explained_variance_ratio=model.explained_variance_ratio.tolist(),
            eigengap_fraction=gap, near_degenerate=gap <= threshold)
    save_json(destination / "pca_model.json", metadata)
    save_arrays(destination / "pca_model.npz", metadata, **arrays)


def reproject(vectors, model_path, *, roi_labels, edge_index, model=None):
    """Project already Fisher-z vectors onto a saved, frozen PC basis.

    ``model_path`` is ``pca_model.npz`` or its directory; ``model`` selects
    a named basis (default: primary). ROI labels and a (2, n_edges) edge_index
    must exactly match the saved order, without automatic reordering. The last
    input dimension is the edge axis; the output replaces it with PC1 and PC2.
    Nonfinite input rows return NaNs. The demeaned sensitivity basis applies its
    saved row-centering before projection; no time-series GSR is performed.
    """
    path = Path(model_path)
    if path.is_dir():
        path /= "pca_model.npz"
    metadata, arrays = load_arrays(path, SCHEMA)
    supplied_index = np.asarray(edge_index)
    if list(roi_labels) != metadata["roi_labels"] or not np.array_equal(supplied_index, arrays["edge_index"]):
        raise ValueError("Ordered ROI labels/edge indices differ from the saved PCA basis")
    key = model if model is not None else metadata["primary_model"]
    settings = metadata["models"].get(key)
    if not settings or settings["status"] != "ok":
        raise ValueError(f"Unavailable saved PCA model: {key}")
    return _project(vectors, arrays[f"{key}__mean"], arrays[f"{key}__components"],
                    settings["preprocess"] == "demean_each_edge_vector")
