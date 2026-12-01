#!/usr/bin/env python3
"""Check the current-file selection gate using isolated temporary fixtures."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("qtp_package", ROOT / "package.py")
package = importlib.util.module_from_spec(spec)
spec.loader.exec_module(package)


def selection(root: Path, files: list[str]) -> None:
    (root / package.SELECTION_FILE).write_text(json.dumps({
        "schema": "QTP-current-distribution-1",
        "release": package.RELEASE,
        "archive_root": package.ARCHIVE_ROOT,
        "files": files,
    }, indent=2) + "\n")


def fixture(parent: Path, name: str) -> tuple[Path, list[str]]:
    root = parent / name
    (root / "data").mkdir(parents=True)
    (root / "figures").mkdir()
    (root / "data/current.json").write_text('{"rate": "0.0002"}\n')
    (root / "figures/current.pdf").write_bytes(b"%PDF fixture publication asset\n")
    (root / "README.txt").write_text("Current fixture.\n")
    shutil.copy2(ROOT / "package.py", root / "package.py")
    names = [package.SELECTION_FILE, package.MANIFEST_FILE,
             package.DATA_HASH_FILE, "package.py", "README.txt",
             "data/current.json", "figures/current.pdf"]
    selection(root, names)
    return root, names


def expect_error(action, exception) -> None:
    try:
        action()
    except exception:
        return
    raise AssertionError(f"Expected {exception.__name__}")


def main() -> None:
    checks = []
    with tempfile.TemporaryDirectory(prefix="qtp-package-gate-") as temporary:
        parent = Path(temporary)
        root, names = fixture(parent, "explicit")
        # An old PDF and unselected JSON would have matched the old suffix scan.
        (root / "figures/old_v45.pdf").write_bytes(b"old image")
        (root / "data/old.json").write_text('{"obsolete": true}\n')
        first = parent / "first.zip"
        package.make_package(root, first)
        with zipfile.ZipFile(first) as archive:
            expected = {f"{package.ARCHIVE_ROOT}/{name}" for name in names}
            assert set(archive.namelist()) == expected
            assert archive.testzip() is None
            hashes = json.loads(archive.read(f"{package.ARCHIVE_ROOT}/{package.DATA_HASH_FILE}"))
            assert set(hashes) == {"data/current.json"}
            assert hashes["data/current.json"] == hashlib.sha256((root / "data/current.json").read_bytes()).hexdigest()
            manifest = json.loads(archive.read(f"{package.ARCHIVE_ROOT}/{package.MANIFEST_FILE}"))
            assert {row["path"] for row in manifest["files"]} == set(names) - {package.MANIFEST_FILE}
            for row in manifest["files"]:
                data = archive.read(f"{package.ARCHIVE_ROOT}/{row['path']}")
                assert len(data) == row["bytes"]
                assert hashlib.sha256(data).hexdigest() == row["sha256"]
        checks.append("unlisted_old_PDF_and_JSON_excluded_from_ZIP_and_data_hashes")
        checks.append("ZIP_manifest_and_data_hashes_share_exact_checked_selection")
        second = parent / "second.zip"
        package.make_package(root, second)
        assert first.read_bytes() == second.read_bytes()
        checks.append("unchanged_current_selection_produces_identical_ZIP_bytes")
        expect_error(lambda: package.make_package(root, root / "inside.zip"), ValueError)
        checks.append("output_inside_source_tree_rejected")

        root, names = fixture(parent, "missing")
        (root / "data/current.json").unlink()
        output = parent / "missing.zip"
        expect_error(lambda: package.make_package(root, output), FileNotFoundError)
        assert not output.exists()
        assert not (root / package.DATA_HASH_FILE).exists()
        checks.append("missing_selected_file_fails_before_metadata_or_ZIP_write")

        for index, bad in enumerate(["../outside.json", "/outside.json", "data/../outside.json",
                                      "data//current.json", "data/./current.json", "data\\current.json",
                                      ".", "C:/outside.json", "history/old.json", "figures/old_v45.pdf"]):
            root, names = fixture(parent, f"unsafe_{index}")
            selection(root, names + [bad])
            expect_error(lambda: package.load_selection(root), ValueError)
        checks.append("traversal_absolute_noncanonical_and_historical_paths_rejected")

        for index, duplicate in enumerate(["data/current.json", "DATA/current.json"]):
            root, names = fixture(parent, f"duplicate_{index}")
            selection(root, names + [duplicate])
            expect_error(lambda: package.load_selection(root), ValueError)
        checks.append("duplicate_and_case_colliding_paths_rejected")

        root, names = fixture(parent, "symlink_file")
        target = parent / "outside.json"
        target.write_text("protected fixture bytes\n")
        (root / "data/current.json").unlink()
        (root / "data/current.json").symlink_to(target)
        expect_error(lambda: package.make_package(root, parent / "symlink_file.zip"), ValueError)
        checks.append("selected_file_symlink_rejected")

        root, names = fixture(parent, "symlink_parent")
        (root / "data").rename(root / "real_data")
        (root / "data").symlink_to(root / "real_data", target_is_directory=True)
        expect_error(lambda: package.make_package(root, parent / "symlink_parent.zip"), ValueError)
        checks.append("selected_parent_symlink_rejected")

        root, names = fixture(parent, "symlink_metadata")
        (root / package.DATA_HASH_FILE).symlink_to(target)
        expect_error(lambda: package.make_package(root, parent / "symlink_metadata.zip"), ValueError)
        assert target.read_text() == "protected fixture bytes\n"
        checks.append("generated_metadata_symlink_rejected_without_touching_target")

    print(json.dumps({"passed": True, "checks": checks}, indent=2))


if __name__ == "__main__":
    main()
