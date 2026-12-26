#!/usr/bin/env python3
"""Deterministic manifest.json builder (SHA-256 of all tracked files, excluding manifest.json itself and .git)."""
import hashlib
import json
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKIP_FILES = {"manifest.json"}
SKIP_DIRS = {".git", "__pycache__", "build"}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    files = {}
    for root, dirs, fnames in os.walk(REPO):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        for fn in sorted(fnames):
            if fn in SKIP_FILES or fn.endswith(".pyc"):
                continue
            full = os.path.join(root, fn)
            rel = os.path.relpath(full, REPO).replace(os.sep, "/")
            files[rel] = sha256_file(full)
    out = {
        "problem": "PC-014560",
        "repo": "xiaohuang-6/pc-14560-d-mixing-lattice",
        "file_count": len(files),
        "files": files,
    }
    with open(os.path.join(REPO, "manifest.json"), "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"WROTE manifest.json tracking {len(files)} files")


if __name__ == "__main__":
    main()
