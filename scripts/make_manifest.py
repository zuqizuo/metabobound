"""Create SHA256 checksum manifests for the reproducibility archive.

Usage (from the repository root):
    python scripts/make_manifest.py            # hash the whole tree (minus excluded dirs)
    python scripts/make_manifest.py --include-data   # also hash data/ (if redistributable)

Writes MANIFEST.sha256 (sha256sum-compatible) and MANIFEST.csv.
"""
import argparse, hashlib, csv
from pathlib import Path

EXCLUDE_DIRS = {".git", "work", "build", "dist", ".venv", ".runtime", "__pycache__", ".idea", ".vscode", ".Rproj.user"}
EXCLUDE_SUFFIX = {".pyc", ".pyo", ".log"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--include-data", action="store_true")
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()
    root = Path(args.root).resolve()
    out = Path(args.out_dir).resolve()
    rows = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if not args.include_data and rel.parts and rel.parts[0] == "data":
            continue
        if p.suffix.lower() in EXCLUDE_SUFFIX or p.name in {"MANIFEST.sha256", "MANIFEST.csv"}:
            continue
        rows.append((rel.as_posix(), p.stat().st_size, sha256(p)))
    (out / "MANIFEST.sha256").write_text(
        "".join(f"{h}  {name}\n" for name, _, h in rows), encoding="utf-8")
    with open(out / "MANIFEST.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["path", "bytes", "sha256"]); w.writerows(rows)
    total = sum(r[1] for r in rows)
    print(f"hashed {len(rows)} files, {total/1e6:.1f} MB -> MANIFEST.sha256, MANIFEST.csv")


if __name__ == "__main__":
    main()
