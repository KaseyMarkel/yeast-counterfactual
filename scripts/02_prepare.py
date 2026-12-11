"""Turn the raw protein table into a strains x proteins log2 matrix.

    python scripts/02_prepare.py data/raw/<protein table> [options]

The loader accepts a wide table (one axis strains, the other proteins) or a
long table (one row per strain-protein measurement). It guesses which axis is
which from the identifiers (yeast ORF names such as YAL001C, or UniProt
accessions) and you can override every guess with a flag.

Names: proteins and deleted genes are converted to standard gene names
(ACT1) using SGD's feature table when it can be downloaded; systematic names
are kept where no standard name exists.

NOTE: written before the real files could be opened (the data host was not
reachable from the build environment). Expect to adjust column flags once.
"""
import argparse
import os
import re
import sys
import urllib.request

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "processed")
ORF = re.compile(r"Y[A-P][LR]\d{3}[WC](-[A-Z])?")
UNIPROT = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$")
SGD_FEATURES = "https://downloads.yeastgenome.org/curation/chromosomal_feature/SGD_features.tab"


def read_any(path, sheet=None):
    low = path.lower()
    if low.endswith((".xlsx", ".xls")):
        return pd.read_excel(path, sheet_name=sheet or 0)
    sep = "\t" if low.endswith((".tsv", ".tsv.gz", ".txt", ".tab")) else ","
    return pd.read_csv(path, sep=sep, low_memory=False)


def frac_like(values, pat):
    v = pd.Series(values).astype(str).str.strip()
    return float(v.str.fullmatch(pat.pattern).mean()) if len(v) else 0.0


def orf_of(x):
    m = ORF.search(str(x))
    return m.group(0) if m else str(x)


def sgd_names():
    path = os.path.join(ROOT, "data", "raw", "SGD_features.tab")
    if not os.path.exists(path):
        try:
            urllib.request.urlretrieve(SGD_FEATURES, path)
        except Exception as e:  # noqa: BLE001
            print(f"SGD feature table not downloaded ({e}); keeping systematic names.")
            return {}
    t = pd.read_csv(path, sep="\t", header=None, dtype=str)
    t = t[t[1] == "ORF"]
    return dict(zip(t[3], t[4].fillna(t[3])))   # systematic -> standard (or itself)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table")
    ap.add_argument("--sheet")
    ap.add_argument("--long", action="store_true", help="table is long format")
    ap.add_argument("--strain-col", help="long: strain column; wide: id column")
    ap.add_argument("--protein-col", help="long: protein column")
    ap.add_argument("--value-col", help="long: value column")
    ap.add_argument("--proteins-in-rows", action="store_true",
                    help="wide table has proteins as rows (default: guessed)")
    ap.add_argument("--already-log2", action="store_true")
    ap.add_argument("--min-present", type=float, default=0.8,
                    help="keep proteins quantified in at least this fraction of strains")
    ap.add_argument("--drop-regex", default=r"(?i)^(wt|wildtype|wild.type|his3|qc|pool|blank)",
                    help="strain ids to drop (controls)")
    ap.add_argument("--no-sgd", action="store_true", help="skip the SGD name lookup")
    args = ap.parse_args()

    df = read_any(args.table, args.sheet)
    if args.long:
        M = df.pivot_table(index=args.strain_col, columns=args.protein_col,
                           values=args.value_col, aggfunc="mean")
    else:
        idc = args.strain_col or df.columns[0]
        M = df.set_index(idc).apply(pd.to_numeric, errors="coerce")
        rows_orf = frac_like(M.index, ORF) + frac_like(M.index, UNIPROT)
        if args.proteins_in_rows or (rows_orf > 0.5 and len(M.index) < len(M.columns)):
            M = M.T
    M.index = M.index.astype(str)
    M.columns = M.columns.astype(str)
    M = M[~M.index.str.match(args.drop_regex)]
    # replicate measurements of one deletion are averaged
    M = M.groupby(M.index.map(orf_of)).mean()
    if not args.already_log2:
        if np.nanmax(M.values) > 100:
            M = np.log2(M.where(M > 0))
    keep = M.notna().mean(axis=0) >= args.min_present
    M = M.loc[:, keep]
    print(f"{M.shape[0]} strains x {M.shape[1]} proteins after filtering "
          f"({(~keep).sum()} proteins dropped for missingness); "
          f"{M.isna().mean().mean():.1%} missing")

    names = {} if args.no_sgd else sgd_names()
    prot_ids = M.columns.to_numpy()
    prot_orf = np.array([orf_of(p) for p in prot_ids])
    if frac_like(prot_ids, UNIPROT) > 0.5:
        print("Protein ids look like UniProt accessions. Add a UniProt->ORF map in this script "
              "(e.g. from UniProt's yeast proteome) to get gene names.")
    prot_names = np.array([names.get(o, o) for o in prot_orf])
    ko_orf = M.index.to_numpy()
    ko_gene = np.array([names.get(o, o) for o in ko_orf])

    os.makedirs(OUT, exist_ok=True)
    np.savez_compressed(os.path.join(OUT, "matrix.npz"), X=M.to_numpy(dtype=float),
                        strains=ko_orf, ko_gene=ko_gene, protein_ids=prot_orf,
                        protein_names=prot_names)
    print(f"Wrote {os.path.join(OUT, 'matrix.npz')}")


if __name__ == "__main__":
    sys.exit(main())
