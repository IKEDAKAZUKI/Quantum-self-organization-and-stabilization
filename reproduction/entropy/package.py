#!/usr/bin/env python3
"""Package the checked current file list, without directory or extension discovery."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
SELECTION_FILE = "DISTRIBUTION_FILES.json"
DATA_HASH_FILE = "SOURCE_DATA_SHA256.json"
MANIFEST_FILE = "DISTRIBUTION_MANIFEST.json"
GENERATED_FILES = {DATA_HASH_FILE, MANIFEST_FILE}
RELEASE = "QTP entropy v65"
ARCHIVE_ROOT = "QTP_Entropy_Reproduction_v65"
FORBIDDEN_DIRECTORIES = {
    "history", "archive", "archives", "feedback", "validation", "review",
    "__pycache__", ".pytest_cache", "node_modules", ".git", "qa",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_relative_name(name: str) -> None:
    if not isinstance(name, str) or not name:
        raise ValueError("Each selected path must be a nonempty string.")
    path = PurePosixPath(name)
    if (not path.parts or path.is_absolute() or path.as_posix() != name
            or any(part in {".", ".."} for part in path.parts)
            or "\\" in name or ":" in name
            or any(ord(char) < 32 or ord(char) == 127 for char in name)):
        raise ValueError(f"Selected path must be a canonical relative POSIX path: {name!r}")
    if any(part.lower() in FORBIDDEN_DIRECTORIES or re.fullmatch(r"v\d+", part.lower())
           for part in path.parts[:-1]):
        raise ValueError(f"Historical or temporary directory is not distributable: {name}")
    for match in re.finditer(r"(?:^|[_-])v(\d+)(?=[_.-]|$)", path.name, flags=re.IGNORECASE):
        if match.group(1) != "65":
            raise ValueError(f"A previous-release filename was selected: {name}")


def regular_file(root: Path, name: str, allow_missing: bool = False) -> Path:
    """Reject symlinks at every listed path component, including metadata outputs."""
    validate_relative_name(name)
    path = root
    parts = PurePosixPath(name).parts
    for index, part in enumerate(parts):
        path = path / part
        try:
            mode = path.lstat().st_mode
        except FileNotFoundError:
            if allow_missing and index == len(parts) - 1:
                return path
            raise FileNotFoundError(f"Required current file or parent is missing: {name}") from None
        if stat.S_ISLNK(mode):
            raise ValueError(f"A selected file or parent is a symlink: {name}")
        if index < len(parts) - 1 and not stat.S_ISDIR(mode):
            raise ValueError(f"A selected parent is not a directory: {name}")
        if index == len(parts) - 1 and not stat.S_ISREG(mode):
            raise ValueError(f"A selected path is not a regular file: {name}")
    return path


def load_selection(root: Path = ROOT) -> tuple[str, ...]:
    selection = json.loads(regular_file(root, SELECTION_FILE).read_text())
    if not isinstance(selection, dict):
        raise ValueError("The distribution selection must be a JSON object.")
    if selection.get("schema") != "QTP-current-distribution-1":
        raise ValueError("Unrecognized distribution selection schema.")
    if selection.get("release") != RELEASE or selection.get("archive_root") != ARCHIVE_ROOT:
        raise ValueError("The selection must identify the current release and archive root.")
    names = selection.get("files")
    if not isinstance(names, list):
        raise ValueError("The selected files must be an explicit JSON array.")
    seen = set()
    for name in names:
        validate_relative_name(name)
        key = name.casefold()
        if key in seen:
            raise ValueError(f"Duplicate or case-colliding selected path: {name}")
        seen.add(key)
    mandatory = {SELECTION_FILE, DATA_HASH_FILE, MANIFEST_FILE, "package.py"}
    if not mandatory.issubset(names):
        raise ValueError(f"Required package metadata is not selected: {sorted(mandatory - set(names))}")
    return tuple(sorted(names))


def selected_data_files(names: tuple[str, ...]) -> tuple[str, ...]:
    """The numerical input set is the data subset of the same checked list."""
    return tuple(name for name in names if PurePosixPath(name).parts[0] == "data")


def write_json(path: Path, value: object) -> None:
    """Replace generated metadata atomically after its target has been validated."""
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                     prefix=".qtp-metadata-", delete=False) as stream:
        temporary = Path(stream.name)
        json.dump(value, stream, indent=2)
        stream.write("\n")
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def write_data_hashes(root: Path, names: tuple[str, ...]) -> dict[str, str]:
    """Hash only the data paths in the checked distribution selection."""
    target = regular_file(root, DATA_HASH_FILE, allow_missing=True)
    hashes = {name: sha(regular_file(root, name)) for name in selected_data_files(names)}
    write_json(target, hashes)
    return hashes


def make_package(root: Path, output: Path) -> dict:
    root = root.resolve()
    output = output.resolve()
    if output == root or root in output.parents:
        raise ValueError("Write the ZIP outside the source tree.")
    names = load_selection(root)
    # Validate every path before writing either generated metadata file.
    for name in names:
        regular_file(root, name, allow_missing=name in GENERATED_FILES)
    data_hashes = write_data_hashes(root, names)
    entries = [
        {"path": name, "bytes": (root / name).stat().st_size,
         "sha256": sha(regular_file(root, name))}
        for name in names if name != MANIFEST_FILE
    ]
    manifest = {
        "release": RELEASE,
        "scope": "Only the checked current paths in DISTRIBUTION_FILES.json are distributed.",
        "selection_file": SELECTION_FILE,
        "data_hashes_file": DATA_HASH_FILE,
        "files": entries,
        "manifest_self_reference": "This selected manifest is included in the ZIP. Its own hash is omitted to avoid a circular definition.",
    }
    write_json(root / MANIFEST_FILE, manifest)
    output.parent.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.fromtimestamp(int(os.environ.get("SOURCE_DATE_EPOCH", "1796083200")), timezone.utc)
    if timestamp.year < 1980:
        raise ValueError("ZIP timestamps must be in 1980 or later.")
    date_time = (timestamp.year, timestamp.month, timestamp.day,
                 timestamp.hour, timestamp.minute, timestamp.second)
    with tempfile.NamedTemporaryFile(dir=output.parent, prefix="qtp-package-", suffix=".zip", delete=False) as stream:
        temporary = Path(stream.name)
    try:
        with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
            for name in names:
                info = zipfile.ZipInfo(f"{ARCHIVE_ROOT}/{name}", date_time)
                info.compress_type = zipfile.ZIP_DEFLATED
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                archive.writestr(info, regular_file(root, name).read_bytes(), compresslevel=9)
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)
    return {
        "output": str(output), "files_including_manifest": len(names),
        "data_files": len(data_hashes),
        "source_bytes": sum((root / name).stat().st_size for name in names),
        "zip_bytes": output.stat().st_size, "zip_sha256": sha(output),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True,
                        help="Destination ZIP outside the source tree")
    args = parser.parse_args()
    print(json.dumps(make_package(ROOT, args.output), indent=2))


if __name__ == "__main__":
    main()
