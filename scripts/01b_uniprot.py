"""Download UniProt's accession -> gene name / ORF table for S. cerevisiae S288C.

    python scripts/01b_uniprot.py

Writes data/raw/uniprot_yeast.tsv (organism 559292) and records the UniProt release.
"""
import hashlib
import os
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
URL = ("https://rest.uniprot.org/uniprotkb/stream?format=tsv"
       "&fields=accession,gene_primary,gene_oln,protein_name,gene_synonym"
       "&query=%28organism_id%3A559292%29")


def main():
    os.makedirs(RAW, exist_ok=True)
    dest = os.path.join(RAW, "uniprot_yeast.tsv")
    with urllib.request.urlopen(URL, timeout=300) as r, open(dest, "wb") as fh:
        release = r.headers.get("X-UniProt-Release", "unknown")
        fh.write(r.read())
    sha = hashlib.sha256(open(dest, "rb").read()).hexdigest()
    with open(os.path.join(RAW, "UNIPROT_RELEASE.txt"), "w") as fh:
        fh.write(f"UniProt release {release}\n{URL}\nsha256 {sha}\n")
    print(f"UniProt release {release}: {sum(1 for _ in open(dest)) - 1} entries -> {dest}")


if __name__ == "__main__":
    main()
