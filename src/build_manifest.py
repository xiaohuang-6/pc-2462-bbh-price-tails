#!/usr/bin/env python3
"""Build and verify SHA-256 manifest.json plus forbidden-file and leak hygiene checks."""

import argparse
import hashlib
import json
import pathlib
import re
import sys

if sys.flags.optimize:
    print("ERROR: Python -O / PYTHONOPTIMIZE is refused.", file=sys.stderr)
    sys.exit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json", "check_output.txt"}
EXCLUDE_BIN = {"src/zerilli_solver"}
FORBIDDEN_SUFFIXES = {".pdf", ".tex", ".h5", ".hdf5", ".pyc", ".pyo"}
LEAK_PATTERNS = [
    re.compile(r"/pscratch/"),
    re.compile(r"/global/homes/"),
    re.compile(r"/global/cfs/"),
    re.compile(r"xiao\.huang@alumni\.emory\.edu"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"gho_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
    re.compile(r"(?<![A-Za-z0-9])xhuang6(?![A-Za-z0-9])"),
    re.compile(r"(?<![A-Za-z0-9])m5446(?![A-Za-z0-9])"),
    re.compile(r"(?<![A-Za-z0-9])nid[0-9]{6}(?![A-Za-z0-9])"),
    re.compile(r"(?<![A-Za-z0-9])login0[0-9](?![A-Za-z0-9])"),
]


def iter_files():
    items = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT).as_posix()
        parts = set(p.relative_to(ROOT).parts[:-1])
        if parts & EXCLUDE_DIRS:
            continue
        if rel in EXCLUDE_BIN or p.name in EXCLUDE_FILES:
            continue
        if p.suffix.lower() in FORBIDDEN_SUFFIXES:
            raise SystemExit(f"FORBIDDEN_FILE: {rel}")
        items.append((rel, p))
    return items


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def scan_leaks(items):
    hits = 0
    for rel, p in items:
        if rel == "src/build_manifest.py":
            continue
        try:
            txt = p.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        for pat in LEAK_PATTERNS:
            for m in pat.finditer(txt):
                print(f"LEAK_HIT {rel}: {m.group(0)}", file=sys.stderr)
                hits += 1
    return hits


def build():
    items = iter_files()
    leaks = scan_leaks(items)
    if leaks:
        raise SystemExit(f"ERROR: LEAK_HITS={leaks}")
    entries = {rel: {"sha256": sha256_file(p), "bytes": p.stat().st_size} for rel, p in items}
    obj = {"schema": "pc-manifest/1", "file_count": len(entries), "files": entries}
    MANIFEST.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")
    print(f"MANIFEST_BUILD_OK files={len(entries)} LEAK_HITS=0")


def verify():
    items = iter_files()
    leaks = scan_leaks(items)
    if leaks:
        raise SystemExit(f"ERROR: LEAK_HITS={leaks}")
    ref = json.loads(MANIFEST.read_text())
    expected = ref["files"]
    actual_keys = [rel for rel, _ in items]
    if sorted(actual_keys) != sorted(expected.keys()):
        missing = sorted(set(expected) - set(actual_keys))
        extra = sorted(set(actual_keys) - set(expected))
        raise SystemExit(f"MANIFEST_FILE_LIST_MISMATCH missing={missing} extra={extra}")
    for rel, p in items:
        got = sha256_file(p)
        if got != expected[rel]["sha256"]:
            raise SystemExit(f"MANIFEST_SHA_MISMATCH {rel}: got={got} exp={expected[rel]['sha256']}")
    print(f"MANIFEST_VERIFY_OK files={len(expected)} LEAK_HITS=0")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if args.build:
        build()
    if args.verify:
        verify()


if __name__ == "__main__":
    main()
