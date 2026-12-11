"""Build the strains x proteins log2 matrix from the Messner et al. 2023 files.

    python scripts/02_prepare_messner.py

Inputs in data/raw/ (from scripts/01_download.py):
  yeast5k_noimpute_wide.csv   proteins (UniProt) x samples, batch-corrected
                              relative intensities, no imputation
  yeast5k_metadata.csv        sample type (ko / HIS3 control / qc), plate, ORF
  uniprot_yeast.tsv           optional: UniProt accession -> gene name and ORF
                              (from rest.uniprot.org). Without it, proteins keep
                              their UniProt accessions and the deleted-protein
                              sanity check is skipped.

Rows are knockout *samples* (not ORFs): the ~150 deletions measured twice are
kept as separate rows, which gives a free reproducibility check.
"""
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
OUT = os.path.join(ROOT, "data", "processed")
ORF = re.compile(r"^Y[A-P][LR]\d{3}[WC](-[A-Z])?$", re.I)


def main(min_present=0.8):
    wide = pd.read_csv(os.path.join(RAW, "yeast5k_noimpute_wide.csv"), index_col=0)
    meta = pd.read_csv(os.path.join(RAW, "yeast5k_metadata.csv"))
    ko = meta[meta["sampletype"] == "ko"].copy()
    parts = ko["Filename"].str.extract(r"_ko_([^_]+)_(.+)_([-0-9.NA]+)$")
    ko["orf"] = parts[0].str.upper()
    # Gene tokens that are all digits (e.g. "3657") are not gene names: fall back to the ORF.
    ko["gene"] = [o if (ORF.match(g) or g.isdigit() or g.upper() == "NA") else g.upper() for o, g in zip(ko["orf"], parts[1])]
    ko = ko[ko["Filename"].isin(wide.columns)]

    X = wide[ko["Filename"]].T            # samples x proteins
    X = np.log2(X.where(X > 0))
    keep = X.notna().mean(axis=0) >= min_present
    X = X.loc[:, keep]
    print(f"{X.shape[0]} knockout samples ({ko['orf'].nunique()} distinct deletions) x "
          f"{X.shape[1]} proteins kept of {len(keep)} (quantified in >= {min_present:.0%} of samples); "
          f"{X.isna().mean().mean():.1%} missing")

    acc = X.columns.to_numpy()
    names, orfs = acc.copy(), np.array([""] * len(acc), dtype=object)
    up = os.path.join(RAW, "uniprot_yeast.tsv")
    if os.path.exists(up):
        u = pd.read_csv(up, sep="\t", dtype=str).fillna("")
        u = u.iloc[:, :4]
        u.columns = ["acc", "gene", "oln", "pname"]
        u["orf"] = u["oln"].str.split(r"[ ;]").str[0].str.upper()
        g = dict(zip(u["acc"], u["gene"]))
        o = dict(zip(u["acc"], u["orf"]))
        first = [a.split(";")[0] for a in acc]
        orfs = np.array([o.get(a, "") for a in first], dtype=object)
        names = np.array([g.get(a) or o.get(a) or a for a, a in zip(first, first)], dtype=object)
        print(f"named {np.mean(names != np.array(first)):.0%} of proteins from UniProt")
    else:
        print("No uniprot_yeast.tsv: proteins keep UniProt accessions, self-check skipped.")

    plate = ko.set_index("Filename").loc[X.index, "Plate (batch) nr"].to_numpy()
    os.makedirs(OUT, exist_ok=True)
    np.savez_compressed(
        os.path.join(OUT, "matrix.npz"), X=X.to_numpy(dtype=float),
        strains=X.index.to_numpy(), ko_orf=ko.set_index("Filename").loc[X.index, "orf"].to_numpy(),
        ko_gene=ko.set_index("Filename").loc[X.index, "gene"].to_numpy(),
        protein_ids=np.where(orfs != "", orfs, acc), protein_acc=acc,
        protein_names=names, plate=plate)
    print(f"Wrote {os.path.join(OUT, 'matrix.npz')}")


if __name__ == "__main__":
    sys.exit(main())
