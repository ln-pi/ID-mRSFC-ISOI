"""Analyze and draw the NIID figure within a fresh A/N pipeline batch."""
from hashlib import sha256 as bytes_sha256
import json
from pathlib import Path

import numpy as np

from srcs.analysis.pairwise import week_positions
from srcs.core.artifacts import publish, sha256, write_json
from srcs.core.identity import code_closure, digest
from srcs.core.runtime import exclusive_run
from srcs.core.staging import staging_directory
from srcs.utils.config import PROJECT_ROOT
from srcs.utils.visualization import saved_config
from srcs.workflow.compare import comparison_mode, load_series
from srcs.workflow.products import verified_index

from .config import load_paper

NUMERIC_SCHEMA = "niid_figure_numeric"
RENDER_SCHEMA = "niid_figure_render"
NUMERIC_DIR = Path("compare/results/niid_figure")
RENDER_DIR = Path("compare/report/niid_figure")
REQUIRED = frozenset({
    "pca_model.npz", "pca_model.json", "pca_loadings.csv", "pca_scores.csv", "centroid_attribution.csv",
    "pc1_mouse_change.csv", "pc1_group_week.csv", "pc1_contrast.csv", "pc1_sensitivity.csv",
    "pattern_change_mouse.csv", "pattern_change_week.csv", "cohort_audit.csv", "panel_status.json",
    "analysis_config.json", "numerical_identity.json",
})
PANEL_PRODUCTS = {
    "heterogeneity": ("D", "heterogeneity", {"heterogeneity_week.csv", "heterogeneity_leave_mouse.csv", "run_repeatability.csv"}),
    "edges": ("F", "edge_effects", {"edge_mouse_change.csv", "edge_contrast.csv", "network_block_contrast.csv",
                                     "edge_test_family.json", "cf_consistency.csv"}),
    "graph": ("G", "spatial", {"nbs_status.json", "nbs_config.json", "nbs_animals.csv", "nbs_edges.csv",
                               "nbs_components.csv", "nbs_component_edges.csv", "nbs_null_max.csv",
                               "nbs_null_max.npz"}),
    "phenotype": ("H", "phenotype", {"phenotype_audit.json"}),
}
ASSET_INPUTS = {"graph": {"mask": ".png", "coordinates": ".csv", "outline": ".json"},
                "phenotype": {"input": ".csv"}}
ESTIMABLE_PRODUCTS = {"H": {"phenotype_matches.csv", "phenotype_association.csv"}}


def _active(analysis, section):
    return analysis.get(section, {}).get("enabled", False)


def _required_products(analysis, panels=None):
    required = set(REQUIRED).union(*(files for section, (_, _, files) in PANEL_PRODUCTS.items()
                                      if _active(analysis, section)))
    graph = (panels or {}).get("G", {})
    if graph.get("render_status") == "ok":
        required.update({"graph_geometry.json", "graph_mask.npz"})
    return required.union(*(files for panel, files in ESTIMABLE_PRODUCTS.items()
                            if (panels or {}).get(panel, {}).get("status") == "ok"))


def _assets_for(analysis, paper_path):
    """Hash exact bytes read from each configured asset; stage only that snapshot."""
    snapshots, identities = {}, {}
    for section, spec in ASSET_INPUTS.items():
        if not _active(analysis, section):
            continue
        snapshots[section], identities[section] = {}, {}
        for key in spec:
            config_name = analysis[section][key]
            row = {"status": "not_configured"}
            if config_name is not None:
                path = (paper_path.parent / config_name).resolve()
                try:
                    if not path.is_file():
                        row = {"status": "missing"}
                    else:
                        contents = path.read_bytes()
                        snapshots[section][key] = contents
                        row = {"status": "read", "sha256": bytes_sha256(contents).hexdigest()}
                except OSError:
                    row = {"status": "unreadable"}
            identities[section][key] = row
    return snapshots, identities


def _stage_assets(snapshots, section, directory):
    paths = dict.fromkeys(ASSET_INPUTS[section])
    for key, contents in snapshots.get(section, {}).items():
        path = directory / (f"{section}-{key}" + ASSET_INPUTS[section][key])
        path.write_bytes(contents)
        paths[key] = path
    return paths


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _paper_path(project, user_path):
    return project / (user_path or "configs/niid_figure.yaml")


def validated_inputs(roots, analysis):
    """Use the shared comparison reader/checks, without making core reports prerequisites."""
    scopes_and_edges = [load_series(root, edge_only=True) for root in roots]
    if comparison_mode(*scopes_and_edges) != "independent":
        raise ValueError("NIID figure requires an independent Aseries/Nseries comparison")
    selection = analysis["scope"]
    atlas = selection["atlas"]
    pairs = {item[0]["series"]: (root, item) for root, item in zip(roots, scopes_and_edges)}
    if set(pairs) != set(selection["groups"]):
        raise ValueError("Saved series must match the paper Aseries and Nseries IDs")
    stores, identities, provenance, positions, maps = {}, {}, {}, [], []
    for group in selection["groups"]:
        root, (scope, hashes, _, _, by_atlas) = pairs[group]
        if scope["branch"] != selection["branch"] or atlas not in by_atlas or scope["runs"] != selection["runs"]:
            raise ValueError(f"{group}: saved branch, atlas or ordered Runs differ from the paper analysis")
        saved_weeks = scope["weeks"]
        if (selection["weeks"] != [w for w in saved_weeks if w in selection["weeks"]]
                or len(saved_weeks) != len(set(saved_weeks))):
            raise ValueError(f"{group}: missing, duplicate or misordered weeks in saved data")
        legacy = analysis["pca"]["legacy_fit_weeks"]
        if legacy != "all" and legacy != [w for w in saved_weeks if w in legacy]:
            raise ValueError(f"{group}: legacy PCA weeks must be an ordered subset of saved weeks")
        store = by_atlas[atlas]
        if (not store.mice or len(store.mice) != len(set(store.mice))
                or len(store.roi_labels) != len(set(store.roi_labels)) or len(store.roi_labels) < 3
                or store.metadata.get("atlas") != atlas or store.valid_record.dtype.kind != "b"
                or not np.isfinite(store.F_z[store.valid_record]).all()):
            raise ValueError(f"{group}: duplicate IDs or invalid finite/validity contract in EdgeStore")
        config = saved_config(root)
        configured_positions = config.get("pairwise", {}).get("week_positions")
        positions.append(week_positions(saved_weeks, configured_positions))
        mapping = config.get("descriptive", {}).get("network_mapping", {})
        if not isinstance(mapping, dict) or any(not isinstance(mapping.get(roi), str) or not mapping[roi].strip()
                                                for roi in store.roi_labels):
            raise ValueError(f"{group}: descriptive.network_mapping must cover the saved ROI labels")
        maps.append({roi: mapping[roi] for roi in store.roi_labels})
        edge_path = root / "results/edges" / f"{atlas}.npz"
        identity_path = root / "metadata/data_identity.json"
        stores[group] = store
        identities[group] = {"data_identity_sha256": hashes["metadata/data_identity.json"],
                             "edge_store_sha256": hashes[str(edge_path)]}
        provenance[group] = {"root": str(root), "data_identity": str(identity_path), "edge_store": str(edge_path)}
    if positions[0] != positions[1]:
        raise ValueError("Saved numerical week positions differ across Aseries and Nseries")
    if maps[0] != maps[1]:
        raise ValueError("Saved ROI network mappings differ across Aseries and Nseries")
    # Animal IDs are scoped by group, including in all published animal keys.
    return stores, identities, provenance, positions[0], maps[0]


def _numerical_payload(analysis, identities, positions, networks, project, *, assets):
    import pandas
    import sklearn

    code = code_closure(project, f"{__package__}.numeric")
    for section, (_, module, _) in PANEL_PRODUCTS.items():
        if _active(analysis, section):
            code.update(code_closure(project, f"{__package__}.{module}"))
    libraries = {"numpy": np.__version__, "pandas": pandas.__version__, "sklearn": sklearn.__version__}
    if _active(analysis, "heterogeneity") or _active(analysis, "graph"):
        import scipy
        libraries["scipy"] = scipy.__version__
    return {
        "schema": NUMERIC_SCHEMA, "analysis": analysis, "inputs": identities,
        "week_positions": positions, "network_mapping": networks,
        "numerical_code": code, "libraries": libraries,
        **({"assets": assets} if assets else {}),
    }


def _verify_numeric(directory):
    path = directory / "index.json"
    index = _read_json(path)
    files = index.get("files")
    if (index.get("schema") != NUMERIC_SCHEMA or index.get("name") != "niid_figure"
            or not isinstance(files, dict) or not REQUIRED <= files.keys()
            or any(Path(name).name != name or not (directory / name).resolve().is_relative_to(directory)
                   for name in files)):
        raise ValueError(f"Invalid NIID numerical index: {path}")
    verified_index(path)
    receipt = _read_json(directory / "numerical_identity.json")
    payload = receipt["identity"]
    if (payload.get("schema") != NUMERIC_SCHEMA or digest(payload) != receipt.get("numerical_hash")
            or _read_json(directory / "analysis_config.json") != payload["analysis"]):
        raise ValueError(f"Invalid NIID numerical identity: {directory}")
    panels = _read_json(directory / "panel_status.json")["panels"]
    if _active(payload["analysis"], "graph"):
        if "nbs_status.json" not in files:
            raise ValueError("Historical NIID G has no NBS results; recompute G from mouse-level data in a fresh batch")
        if _read_json(directory / "nbs_status.json") != panels.get("G"):
            raise ValueError("NIID NBS status disagrees with the panel status")
    missing = _required_products(payload["analysis"], panels) - files.keys()
    if missing:
        hint = (" Recompute NIID G from mouse-level data in a fresh batch; this bundle predates the current NBS contract."
                if missing & {"graph_mask.npz", "nbs_null_max.npz", "nbs_status.json"} else "")
        raise ValueError(f"Required panel products missing from NIID numerical index: {path}: "
                         f"{', '.join(sorted(missing))}.{hint}")
    return receipt


def _write_numeric(destination, stores, payload, provenance, *, snapshots):
    from .numeric import compute

    with exclusive_run(destination.parent / "niid_figure.lock"):
        with staging_directory(destination.parent, "niid-numeric") as staging:
            stage = staging / "products"
            stage.mkdir()
            for group, source in provenance.items():
                saved = payload["inputs"][group]
                if any(sha256(source[key]) != saved[key + "_sha256"] for key in ("data_identity", "edge_store")):
                    raise ValueError(f"Input changed after validation: {group}")
            analysis = payload["analysis"]
            compute(stores, analysis, stage, week_positions=payload["week_positions"])
            status_path = stage / "panel_status.json"
            status = _read_json(status_path)
            if _active(analysis, "heterogeneity"):
                from .heterogeneity import compute_d
                status["panels"]["D"] = compute_d(stores, analysis, stage)
            if _active(analysis, "edges"):
                from .edge_effects import compute_f
                status["panels"]["F"] = compute_f(stores, analysis, stage, network_mapping=payload["network_mapping"])
            if "graph" in analysis:
                from .spatial import compute_g
                status["panels"]["G"] = compute_g(stores, analysis, stage, assets=_stage_assets(snapshots, "graph", staging))
            if _active(analysis, "phenotype"):
                from .phenotype import compute_h
                status["panels"]["H"] = compute_h(stores, analysis, stage,
                    assets=_stage_assets(snapshots, "phenotype", staging), week_positions=payload["week_positions"])
            for section, (panel, _, _) in PANEL_PRODUCTS.items():
                if not _active(analysis, section) and panel not in status["panels"]:
                    status["panels"][panel] = {"status": "disabled", "reason": f"analysis.{section} is disabled"}
            write_json(status_path, status)
            write_json(stage / "analysis_config.json", analysis)
            write_json(stage / "numerical_identity.json", {
                "numerical_hash": digest(payload), "identity": payload, "source_paths": provenance,
            })
            if not _required_products(analysis, status["panels"]) <= {path.name for path in stage.iterdir() if path.is_file()}:
                raise RuntimeError("NIID numerical stage did not produce every required artifact")
            publish(stage / "index.json", "niid_figure", NUMERIC_SCHEMA, sorted(stage.iterdir()))
            stage.rename(destination)
    return _verify_numeric(destination)


def _write_render(numeric, destination, paper, receipt):
    import matplotlib
    from . import render
    from srcs.core.artifacts import artifact_path

    index = numeric / "index.json"
    reference = artifact_path(index, destination)
    render_identity = {
        "schema": RENDER_SCHEMA, "numerical_hash": receipt["numerical_hash"],
        "numerical_index_sha256": sha256(index), "settings": paper["render"],
        "renderer_sha256": sha256(render.__file__), "matplotlib": matplotlib.__version__,
    }
    with exclusive_run(destination.parent / "niid_figure.lock"):
        with staging_directory(destination.parent, "niid-render") as staging:
            stage = staging / "products"
            stage.mkdir()
            render.render(numeric, stage, paper)
            scales = _read_json(stage / "color_scales.json")
            if "G" in scales["panels"]:
                render_identity["displayed_graph"] = scales["panels"]["G"]
            write_json(stage / "manifest.json", {**render_identity, "render_hash": digest(render_identity),
                                                "numerical_index": reference})
            publish(stage / "index.json", "niid_figure", RENDER_SCHEMA, sorted(stage.iterdir()))
            stage.rename(destination)
    verified_index(destination / "index.json")


def validate_batch(contexts, *, paper_config=None):
    """Check paper settings against configured acquisition axes before running workers."""
    paper_path = _paper_path(PROJECT_ROOT, paper_config).resolve()
    paper = load_paper(paper_path)
    expected = paper["analysis"]["scope"]
    scopes = [context.data_identity["scope"] for context in contexts]
    if len(scopes) != 2 or {scope["series"] for scope in scopes} != set(expected["groups"]):
        raise ValueError("NIID requires one Aseries and one Nseries configuration")
    if any(scopes[0][key] != scopes[1][key] for key in ("partitions", "weeks", "runs")):
        raise ValueError("NIID requires identical configured partitions, weeks and Runs")
    for scope in scopes:
        if (scope["branch"] != expected["branch"] or scope["runs"] != expected["runs"]
                or expected["atlas"] not in {item["name"] for item in scope["partitions"]}
                or expected["weeks"] != [week for week in scope["weeks"] if week in expected["weeks"]]):
            raise ValueError(f"{scope['series']}: configured branch, atlas, weeks or Runs differ from the paper")
    return paper_path, paper


def run_batch(outputs, contexts, *, destination, paper_config=None, prepared=None):
    """Consume both series' freshly produced EdgeStores and publish analysis and figures together."""
    paper_path, paper = prepared if prepared is not None else validate_batch(contexts, paper_config=paper_config)
    roots = [Path(path).resolve() for path in outputs]
    analysis = paper["analysis"]
    stores, hashes, sources, positions, networks = validated_inputs(roots, analysis)
    snapshots, assets = _assets_for(analysis, paper_path)
    payload = _numerical_payload(analysis, hashes, positions, networks, PROJECT_ROOT, assets=assets)
    destination = Path(destination).resolve()
    numeric = destination.parent / NUMERIC_DIR
    report = destination.parent / RENDER_DIR
    receipt = _write_numeric(numeric, stores, payload, sources, snapshots=snapshots)
    _write_render(numeric, report, paper, receipt)
    return [{"numeric": numeric, "path": report, "numerical_hash": receipt["numerical_hash"]}]


def render_saved(numeric, report, paper_path):
    """Read a verified NBS-era bundle and publish a new report, never recalculate."""
    numeric, report = Path(numeric).resolve(), Path(report).resolve()
    if report.exists() or report.is_relative_to(numeric):
        raise ValueError("NIID rerender needs a new report directory outside the numerical bundle")
    if numeric.parts[-3:] == NUMERIC_DIR.parts and report.is_relative_to(numeric.parents[2]):
        raise ValueError("NIID rerender must publish outside the source batch")
    paper = load_paper(paper_path)
    receipt = _verify_numeric(numeric)
    if paper["analysis"] != receipt["identity"]["analysis"]:
        raise ValueError("Rerender may change render settings only; recompute from mouse data for changes to analysis")
    report.parent.mkdir(parents=True, exist_ok=True)
    _write_render(numeric, report, paper, receipt)
    return report


def _render_cli():
    import argparse

    parser = argparse.ArgumentParser(description="Render a verified NIID numerical bundle without recalculation")
    parser.add_argument("--numeric", type=Path, required=True, help="Existing compare/results/niid_figure directory")
    parser.add_argument("--paper-config", type=Path, required=True, help="Original analysis with optional render-only edits")
    parser.add_argument("--destination", type=Path, required=True, help="Fresh report directory outside the source batch")
    args = parser.parse_args()
    try:
        print(render_saved(args.numeric, args.destination, args.paper_config))
    except (OSError, ValueError) as exc:
        parser.exit(2, f"NIID rerender: {exc}\n")


if __name__ == "__main__":
    _render_cli()
