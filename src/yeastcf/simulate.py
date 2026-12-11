"""Simulated knockout proteomes with a known answer.

Used for tests and for checking that the counterfactual model finds planted,
protein-specific effects that a naive per-protein z-score misses. The structure
mimics what makes real knockout proteomes hard: a strong growth-rate axis,
plate/batch shifts, co-varying protein complexes, missing values, and the
deleted protein itself being absent from its own strain.
"""
from __future__ import annotations

import numpy as np


def simulate(n_strains: int = 1500, n_proteins: int = 600, seed: int = 1,
             frac_strains_specific: float = 0.05, n_batches: int = 40):
    rng = np.random.default_rng(seed)
    n, p = n_strains, n_proteins

    # protein modules (complexes / pathways), sizes 3-30
    module = np.empty(p, dtype=int)
    i, m = 0, 0
    while i < p:
        size = int(rng.integers(3, 31))
        module[i:i + size] = m
        i += size
        m += 1
    n_mod = m

    base = rng.normal(17, 2, p)                       # log2 abundance
    growth_load = rng.normal(0, 0.35, p)
    growth_load[module < 3] = np.abs(rng.normal(0.9, 0.2, (module < 3).sum()))   # ribosome-like
    growth_load[(module >= 3) & (module < 5)] = -np.abs(rng.normal(0.8, 0.2, ((module >= 3) & (module < 5)).sum()))  # stress-like
    mod_load = np.abs(rng.normal(0.6, 0.2, p))
    batch_load = rng.normal(0, 0.25, p)

    growth = rng.normal(0, 1, n)
    slow = rng.random(n) < 0.08
    growth[slow] -= rng.exponential(2.0, slow.sum())   # a tail of slow growers
    batch = rng.integers(0, n_batches, n)
    batch_shift = rng.normal(0, 1, (n_batches, p)) * batch_load
    mod_act = rng.normal(0, 0.3, (n, n_mod))
    hit = rng.random((n, n_mod)) < 0.01                # occasional module-wide responses
    mod_act[hit] += rng.normal(0, 2.0, hit.sum())

    X = (base
         + np.outer(growth, growth_load)
         + mod_act[:, module] * mod_load
         + batch_shift[batch]
         + rng.normal(0, 0.25, (n, p)))

    # planted protein-specific effects (the ground truth "surprises")
    truth = np.zeros((n, p), dtype=bool)
    for s in np.where(rng.random(n) < frac_strains_specific)[0]:
        k = int(rng.integers(1, 5))
        prots = rng.choice(p, k, replace=False)
        X[s, prots] += rng.choice([-1, 1], k) * rng.uniform(1.5, 3.0, k)
        truth[s, prots] = True

    # each strain deletes one gene; about a third of deleted genes are measured proteins
    deleted = np.full(n, -1)
    measured_ko = rng.random(n) < 0.35
    deleted[measured_ko] = rng.integers(0, p, measured_ko.sum())
    for s in np.where(deleted >= 0)[0]:
        X[s, deleted[s]] = np.nan

    # missingness: random plus more in low-abundance proteins
    pmiss = 0.02 + 0.10 * (base < 15)
    X[rng.random((n, p)) < pmiss] = np.nan

    proteins = np.array([f"P{j:04d}" for j in range(p)])
    strains = np.array([f"KO{i:04d}" for i in range(n)])
    ko_gene = np.array([proteins[d] if d >= 0 else f"G{i:04d}" for i, d in enumerate(deleted)])
    return dict(X=X, truth=truth, proteins=proteins, strains=strains,
                ko_gene=ko_gene, batch=batch, growth=growth, module=module)
