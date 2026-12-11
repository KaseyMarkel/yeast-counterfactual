"""Summary tables built from a CounterfactualResult."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd


def self_mask(ko_gene, protein_ids, protein_names=None):
    """n x p boolean: True where the protein is the strain's own deleted gene."""
    ids = {g: j for j, g in enumerate(protein_ids)}
    if protein_names is not None:
        for j, g in enumerate(protein_names):
            ids.setdefault(g, j)
    m = np.zeros((len(ko_gene), len(protein_ids)), dtype=bool)
    for i, g in enumerate(ko_gene):
        j = ids.get(g)
        if j is not None:
            m[i, j] = True
    return m


_ORF_POS = re.compile(r"^Y([A-P])([LR])(\d{3})[WC]", re.I)


def neighbouring(ko_orf, protein_orf, window=2):
    """True when two systematic ORF names sit on the same chromosome arm within
    ``window`` positions, a proxy for adjacent genes (ORF numbers run along each arm).
    Deleting a gene can change its neighbour's expression, so these surprises say more
    about the deletion cassette than about biology."""
    a, b = _ORF_POS.match(str(ko_orf) or ""), _ORF_POS.match(str(protein_orf) or "")
    if not a or not b or str(ko_orf).upper() == str(protein_orf).upper():
        return False
    return (a.group(1).upper(), a.group(2).upper()) == (b.group(1).upper(), b.group(2).upper()) \
        and abs(int(a.group(3)) - int(b.group(3))) <= window


def top_surprises(res, strains, ko_label, prot_label, selfm, k=500):
    z = np.where(selfm, np.nan, res.surprise_z)
    flat = np.abs(z).ravel()
    flat = np.where(np.isfinite(flat), flat, -1)
    idx = np.argpartition(-flat, min(k, flat.size - 1))[:k]
    idx = idx[np.argsort(-flat[idx])]
    i, j = np.unravel_index(idx, z.shape)
    return pd.DataFrame({
        "strain": strains[i],
        "knockout": ko_label[i],
        "protein": prot_label[j],
        "measured_log2": res.measured[i, j],
        "counterfactual_log2": res.predicted[i, j],
        "residual_log2": res.residual[i, j],
        "surprise_z": res.surprise_z[i, j],
        "naive_z": res.naive_z[i, j],
        "protein_r2": res.r2[j],
        "row_i": i, "col_j": j,
    })


def strain_summary(res, strains, ko_label, prot_label, selfm, thresh=5.0, top=3):
    zc = np.where(selfm, np.nan, res.surprise_z)
    zn = np.where(selfm, np.nan, res.naive_z)
    n_cf = np.sum(np.abs(np.nan_to_num(zc)) > thresh, axis=1)
    n_naive = np.sum(np.abs(np.nan_to_num(zn)) > thresh, axis=1)
    tops = []
    a = np.abs(np.nan_to_num(zc))
    for i in range(len(strains)):
        o = np.argsort(-a[i])[:top]
        tops.append("; ".join(f"{prot_label[j]} ({zc[i, j]:+.1f})" for j in o if a[i, j] > 0))
    return pd.DataFrame({"strain": strains, "knockout": ko_label,
                         "n_specific_surprises": n_cf, "n_naive_outliers": n_naive,
                         "top_surprises": tops})


def self_check(res, selfm):
    """Where the deleted protein was still quantified in its own strain, how low is it?

    Returns (n_with_self_measured, fraction whose surprise z is < -3, median z).
    """
    zs = res.surprise_z[selfm]
    zs = zs[np.isfinite(zs)]
    if zs.size == 0:
        return 0, float("nan"), float("nan")
    return int(zs.size), float(np.mean(zs < -3)), float(np.median(zs))
