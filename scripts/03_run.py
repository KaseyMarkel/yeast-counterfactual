"""Fit the counterfactual model on the real matrix and build every figure.

    python scripts/03_run.py

Reads data/processed/matrix.npz, writes results/messner2023/ and docs/index.html
(the GitHub Pages explorer) and figures/hero.png.
"""
import os
import shutil
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from yeastcf.pipeline import run  # noqa: E402


def main():
    d = np.load(os.path.join(ROOT, "data", "processed", "matrix.npz"), allow_pickle=True)
    out = os.path.join(ROOT, "results", "messner2023")
    n, p = d["X"].shape
    # ORFs whose own protein the authors still detect in the knockout (Messner et al. 2023 file).
    det = pd.read_csv(os.path.join(ROOT, "data", "raw", "Detection_of_KO_proteins.csv"))
    still_seen = det.loc[det["Detection of KO Protein"].eq("Not missing"), "orf"].tolist()
    have_names = not np.array_equal(d["protein_names"], d["protein_ids"])
    res, top, summ, stats = run(
        d["X"], d["strains"], d["ko_gene"], d["protein_ids"], d["protein_names"], out,
        title="What each protein should have been",
        subtitle=(f"{n:,} yeast deletion strains × {p:,} proteins (Messner et al. 2023). "
                  "Each protein is predicted from the rest of its strain's proteome; the surprises stand out."),
        html_name="index.html", png_name="hero.png",
        ko_orf=d["ko_orf"], self_measured_orfs=None if have_names else still_seen)
    os.makedirs(os.path.join(ROOT, "docs"), exist_ok=True)
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
    shutil.copy(os.path.join(out, "index.html"), os.path.join(ROOT, "docs", "index.html"))
    shutil.copy(os.path.join(out, "hero.png"), os.path.join(ROOT, "figures", "hero.png"))
    print({k: v for k, v in stats.items() if k != "cv_table"})
    print(top.drop(columns=["row_i", "col_j"]).head(25).to_string(index=False))


if __name__ == "__main__":
    main()
