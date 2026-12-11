"""Download the Messner et al. 2023 knockout proteome data from Mendeley Data.

    python scripts/01_download.py            # list files, download tables
    python scripts/01_download.py --list     # list only

Dataset: https://data.mendeley.com/datasets/w8jtmnszd9
If the API route fails (Mendeley changes it now and then), download the
protein-quantity table by hand from that page into data/raw/ and run
scripts/02_prepare.py on it.

Every downloaded file's SHA-256 is written to data/raw/MANIFEST.tsv so the
analysis can say exactly which version it used.
"""
import argparse
import hashlib
import json
import os
import sys
import urllib.request

DATASET = "w8jtmnszd9"
API = "https://data.mendeley.com/public-api/datasets"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
KEEP = (".csv", ".tsv", ".txt", ".xlsx", ".gz", ".zip", ".parquet", ".rds", ".tab")


def get_json(url):
    with urllib.request.urlopen(url, timeout=60) as r:
        return json.load(r)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--max-mb", type=float, default=2000)
    args = ap.parse_args()
    os.makedirs(RAW, exist_ok=True)
    try:
        meta = get_json(f"{API}/{DATASET}")
        version = meta.get("version")
        files = get_json(f"{API}/{DATASET}/files?folder_id=root&version={version}")
    except Exception as e:  # noqa: BLE001
        sys.exit(f"Could not reach the Mendeley API ({e}).\n"
                 f"Download the files by hand from https://data.mendeley.com/datasets/{DATASET} "
                 f"into {RAW} and continue with scripts/02_prepare.py.")
    print(f"{meta.get('name', DATASET)}  (version {version}, {len(files)} files)")
    rows = []
    for f in files:
        name = f.get("filename") or f.get("name")
        size = (f.get("size") or f.get("content_details", {}).get("size") or 0) / 1e6
        url = (f.get("content_details", {}) or {}).get("download_url") or f.get("download_url")
        print(f"  {size:9.1f} MB  {name}")
        if args.list or not url or not name.lower().endswith(KEEP) or size > args.max_mb:
            continue
        dest = os.path.join(RAW, os.path.basename(name))
        if not os.path.exists(dest):
            urllib.request.urlretrieve(url, dest)
        rows.append((os.path.basename(name), f"{size:.1f}", sha256(dest)))
    if rows:
        with open(os.path.join(RAW, "MANIFEST.tsv"), "w") as fh:
            fh.write(f"# Mendeley dataset {DATASET} version {version}\nfile\tsize_mb\tsha256\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        print(f"Wrote {len(rows)} files and MANIFEST.tsv to {RAW}")


if __name__ == "__main__":
    main()
