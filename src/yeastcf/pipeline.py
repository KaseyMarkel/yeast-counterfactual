"""End-to-end: matrix in, tables + hero figure + explorer out."""
from __future__ import annotations

import json
import os

import numpy as np

from .explorer import build_explorer
from .labels import protein_label, strain_label
from .model import fit_counterfactual
from .plots import hero
from .tables import neighbouring, self_check, self_mask, strain_summary, top_surprises


def run(X, strains, ko_gene, protein_ids, protein_names, outdir, title, subtitle,
        banner=None, html_name="index.html", png_name="hero.png", max_detail=500,
        lams=(0.3, 1.0, 2.0, 4.0, 8.0, 16.0), n_folds=5, seed=0,
        ko_orf=None, self_measured_orfs=None, self_z_cut=-6.0):
    """Run everything.

    When protein names are not available, the deleted gene's own protein can't be
    matched by name. ``self_measured_orfs`` (ORFs whose protein the authors say is
    still detected in its own knockout) then lets us mask it by inference: in those
    strains, the single most depleted protein is taken to be the deleted one if its
    surprise is below ``self_z_cut``. Inferred pairs are written to inferred_self.csv.
    """
    os.makedirs(outdir, exist_ok=True)
    strains = np.asarray(strains)
    ko_gene = np.asarray(ko_gene)
    protein_ids = np.asarray(protein_ids)
    protein_names = np.asarray(protein_names)

    res = fit_counterfactual(X, lams=lams, n_folds=n_folds, seed=seed)
    selfm = self_mask(ko_gene, protein_ids, protein_names)
    if ko_orf is not None:  # match on the systematic ORF name too, which is unambiguous
        selfm |= self_mask(np.asarray([str(o).upper() for o in ko_orf]), protein_ids)
    inferred = []
    if self_measured_orfs is not None and ko_orf is not None:
        wanted = {str(o).upper() for o in self_measured_orfs}
        for i, o in enumerate(np.asarray(ko_orf)):
            if str(o).upper() in wanted and not selfm[i].any():
                z = res.surprise_z[i]
                if np.isfinite(z).any():
                    j = int(np.nanargmin(z))
                    if z[j] < self_z_cut:
                        selfm[i, j] = True
                        inferred.append((strains[i], str(o), ko_gene[i], protein_ids[j], float(z[j])))
    ko_label = np.array([strain_label(g) for g in ko_gene])
    prot_label = np.array([protein_label(g) for g in protein_names])

    top = top_surprises(res, strains, ko_label, prot_label, selfm, k=2000)
    if ko_orf is not None:
        ko_orf_arr = np.asarray(ko_orf)
        top.insert(3, "neighbouring_gene", [neighbouring(ko_orf_arr[i], protein_ids[j])
                                            for i, j in zip(top["row_i"], top["col_j"])])
    summ = strain_summary(res, strains, ko_label, prot_label, selfm)
    top.drop(columns=["row_i", "col_j"]).to_csv(os.path.join(outdir, "top_surprises.csv"), index=False)
    summ.to_csv(os.path.join(outdir, "strain_summary.csv"), index=False)
    import pandas as pd
    if inferred:
        pd.DataFrame(inferred, columns=["strain", "ko_orf", "ko_gene", "protein_id", "surprise_z"]).to_csv(
            os.path.join(outdir, "inferred_self.csv"), index=False)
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
                 n_inferred_self=len(inferred), self_measured=n_self, self_frac_z_below_minus3=frac_low, self_median_z=med_self,
                 **counts)
    with open(os.path.join(outdir, "run_stats.json"), "w") as f:
        json.dump(stats, f, indent=2)
    np.savez_compressed(os.path.join(outdir, "counterfactual.npz"),
                        predicted=res.predicted.astype("float32"), r2=res.r2,
                        residual_sd=res.residual_sd, strains=strains, ko_gene=ko_gene, protein_ids=protein_ids,
                        protein_names=protein_names)
    return res, top, summ, stats
