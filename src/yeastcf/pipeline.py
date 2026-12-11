"""End-to-end: matrix in, tables + hero figure + explorer out."""
from __future__ import annotations

import json
import os

import numpy as np

from .explorer import build_explorer
from .labels import protein_label, strain_label
from .model import fit_counterfactual
from .plots import hero
from .tables import self_check, self_mask, strain_summary, top_surprises


def run(X, strains, ko_gene, protein_ids, protein_names, outdir, title, subtitle,
        banner=None, html_name="index.html", png_name="hero.png", max_detail=500,
        lams=(0.01, 0.03, 0.1, 0.3, 1.0, 3.0), n_folds=5, seed=0):
    os.makedirs(outdir, exist_ok=True)
    strains = np.asarray(strains)
    ko_gene = np.asarray(ko_gene)
    protein_ids = np.asarray(protein_ids)
    protein_names = np.asarray(protein_names)

    res = fit_counterfactual(X, lams=lams, n_folds=n_folds, seed=seed)
    selfm = self_mask(ko_gene, protein_ids, protein_names)
    ko_label = np.array([strain_label(g) for g in ko_gene])
    prot_label = np.array([protein_label(g) for g in protein_names])

    top = top_surprises(res, strains, ko_label, prot_label, selfm, k=2000)
    summ = strain_summary(res, strains, ko_label, prot_label, selfm)
    top.drop(columns=["row_i", "col_j"]).to_csv(os.path.join(outdir, "top_surprises.csv"), index=False)
    summ.to_csv(os.path.join(outdir, "strain_summary.csv"), index=False)
    import pandas as pd
    pd.DataFrame({"protein_id": protein_ids, "protein": prot_label, "oof_r2": res.r2}).to_csv(
        os.path.join(outdir, "protein_r2.csv"), index=False)

    counts = hero(res, top, selfm, os.path.join(outdir, png_name), title, subtitle, banner=banner)
    build_explorer(res, strains, ko_label, prot_label, selfm, top, summ,
                   os.path.join(outdir, html_name), title, subtitle,
                   banner=banner, max_detail=max_detail)
    n_self, frac_low, med_self = self_check(res, selfm)
    stats = dict(n_strains=int(res.measured.shape[0]), n_proteins=int(res.measured.shape[1]),
                 frac_missing=float(np.mean(~np.isfinite(res.measured))),
                 lam=res.lam, cv_table=res.cv_table,
                 median_oof_r2=float(np.nanmedian(res.r2)),
                 self_measured=n_self, self_frac_z_below_minus3=frac_low, self_median_z=med_self,
                 **counts)
    with open(os.path.join(outdir, "run_stats.json"), "w") as f:
        json.dump(stats, f, indent=2)
    np.savez_compressed(os.path.join(outdir, "counterfactual.npz"),
                        predicted=res.predicted.astype("float32"), r2=res.r2,
                        residual_sd=res.residual_sd, strains=strains, ko_gene=ko_gene, protein_ids=protein_ids,
                        protein_names=protein_names)
    return res, top, summ, stats
