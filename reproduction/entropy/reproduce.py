#!/usr/bin/env python3
"""Replay the analytic calculations and verify the retained empirical summaries.

The late entropy means and their covariance are reaggregated from the saved
parent scores. The empirical figure panels are preserved vector assets.
Figure layouts and the analytic reservoir curve are regenerated. No original
lattice trajectories or fitted reference models are reconstructed.

Use --output-dir with an empty directory outside the source tree to retain
results. Otherwise a temporary directory is removed after successful replay.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from package import DATA_HASH_FILE, SELECTION_FILE, load_selection, regular_file, selected_data_files

ROOT = Path(__file__).resolve().parent


def equal_scalar(a, b, where):
    if a == b:
        return
    try:
        x, y = float(a), float(b)
    except (TypeError, ValueError):
        raise AssertionError(f"Text mismatch at {where}: {a!r} != {b!r}") from None
    if math.isnan(x) and math.isnan(y):
        return
    if not math.isclose(x, y, rel_tol=2e-11, abs_tol=2e-13):
        raise AssertionError(f"Numerical mismatch at {where}: {a!r} != {b!r}")


def equal_json(a, b, where):
    if isinstance(a, dict):
        assert isinstance(b, dict) and a.keys() == b.keys(), where
        for key in a:
            equal_json(a[key], b[key], f"{where}/{key}")
    elif isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), where
        for i, (x, y) in enumerate(zip(a, b)):
            equal_json(x, y, f"{where}/{i}")
    else:
        equal_scalar(a, b, where)


def check_file(reference, reproduced):
    assert reproduced.is_file(), f"Missing regenerated result: {reproduced}"
    if reference.suffix == ".json":
        equal_json(json.loads(reference.read_text()), json.loads(reproduced.read_text()), reference.name)
    elif reference.suffix == ".csv":
        with reference.open(newline="") as stream:
            left = list(csv.reader(stream))
        with reproduced.open(newline="") as stream:
            right = list(csv.reader(stream))
        assert len(left) == len(right), reference.name
        for i, (row_a, row_b) in enumerate(zip(left, right)):
            assert len(row_a) == len(row_b), (reference.name, i)
            for j, (a, b) in enumerate(zip(row_a, row_b)):
                equal_scalar(a, b, f"{reference.name}:{i+1}:{j+1}")
    else:
        assert reference.read_bytes() == reproduced.read_bytes(), reference.name


def reproduce(output):
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError(f"Output directory must be empty: {output}")
    selected_names = load_selection(ROOT)
    data_names = selected_data_files(selected_names)
    manifest = json.loads(regular_file(ROOT, DATA_HASH_FILE).read_text())
    if not isinstance(manifest, dict) or set(manifest) != set(data_names):
        raise ValueError("The data hash keys must exactly match the data paths in DISTRIBUTION_FILES.json.")
    for name, digest in manifest.items():
        actual = hashlib.sha256(regular_file(ROOT, name).read_bytes()).hexdigest()
        assert actual == digest, f"Input checksum mismatch: {name}"
    reference_audit = json.loads(regular_file(
        ROOT, "code/reference_definition/reference_definition_audit.json").read_text())
    for row in reference_audit["files"]:
        assert row["path"] in selected_names, row["path"]
        actual = hashlib.sha256(regular_file(ROOT, row["path"]).read_bytes()).hexdigest()
        assert actual == row["sha256"], f"Reference-source checksum mismatch: {row['path']}"
    env = os.environ.copy()
    env["QTP_OUTPUT_DIR"] = str(output)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["MPLCONFIGDIR"] = str(output / "matplotlib")
    tasks = [
        ("reservoir_correlations/evaluate_record_bound.py", []),
        ("coherence_comparison/evaluate_coherence_gap.py", []),
        ("full_generator_bounds/evaluate_bounds.py", []),
        ("count_sector_increase/verify_count_sector_increase.py",
         ["--output", str(output / "count_sector_increase/results.json")]),
        ("release_claims/verify_claims.py", []),
        ("figures/compose_figures.py", ["--output-dir", str(output / "figures")]),
    ]
    for name, arguments in tasks:
        if f"code/{name}" not in selected_names:
            raise ValueError(f"Replay code is not selected for distribution: {name}")
        print(f"Replaying {name}", flush=True)
        process = subprocess.run([sys.executable, str(regular_file(ROOT, f"code/{name}")), *arguments],
                                 cwd=output, env=env, text=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if process.returncode:
            raise RuntimeError(f"{name} failed\n{process.stdout}")
    checked = []
    prefix = "data/reference_results/"
    for name in data_names:
        if name.startswith(prefix):
            relative = Path(name.removeprefix(prefix))
            check_file(regular_file(ROOT, name), output / relative)
            checked.append(relative.as_posix())
    for component, names in {
        "full_generator_bounds": ("results.json", "curve.csv"),
        "count_sector_increase": ("results.json",),
        "release_claims": ("results.json",),
    }.items():
        for name in names:
            selected = f"data/{component}/{name}"
            if selected not in data_names:
                raise ValueError(f"Required replay result is not selected: {selected}")
            check_file(regular_file(ROOT, selected), output / component / name)
            checked.append(f"{component}/{name}")
    figures = ("entropy_diagnostics.pdf", "entropy_common_times.pdf")
    for name in figures:
        figure = output / "figures" / name
        assert figure.is_file() and figure.stat().st_size > 1000, f"Missing regenerated figure: {name}"
    summary = {
        "passed": True,
        "distribution_selection_file": SELECTION_FILE,
        "data_hash_selection_matches_distribution": True,
        "selected_data_files_verified": len(manifest),
        "reference_definition_source_files_verified": len(reference_audit["files"]),
        "regenerated_result_files_checked": checked,
        "regenerated_figures": [f"figures/{name}" for name in figures],
        "numeric_comparison_tolerance": {"relative": 2e-11, "absolute": 2e-13},
        "late_entropy_scope": "Reaggregation of the included 13,320 parent scores, including 60 means and 1,200 covariance entries.",
        "probability_scope": "Completion and persistence endpoints are recomputed from saved counts using the original allocations. Register turnover lower endpoints are checked as archived summaries.",
        "figure_scope": "Empirical curves are preserved vectors. Tinos/STIX labels, current layouts and the analytic reservoir bounds are regenerated.",
        "new_lattice_trajectories": 0,
        "new_reference_fits": 0,
        "raw_trajectory_replay": False,
        "reference_models_rescored": False,
        "new_probability_events": 0,
    }
    (output / "reproduction_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path,
                        help="Empty external directory to retain regenerated results and figures")
    args = parser.parse_args()
    if args.output_dir:
        output = args.output_dir.resolve()
        if output == ROOT or ROOT in output.parents:
            raise ValueError("Retain replay outputs outside the distributed source tree.")
        reproduce(output)
    else:
        with tempfile.TemporaryDirectory(prefix="qtp-entropy-reproduction-") as temporary:
            reproduce(Path(temporary))


if __name__ == "__main__":
    main()
