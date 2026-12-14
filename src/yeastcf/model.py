"""Counterfactual protein levels: what would each protein be in each knockout,
given everything else measured in that knockout?

Method
------
For protein j in strain i we want E[x_ij | x_i,-j], learned from *other*
strains. With standardized data and a ridge-regularized covariance
Sigma = S + lam*I, the Gaussian conditional mean of z_j given all other z is

    E[z_j | z_-j] = -(1/Theta_jj) * sum_{k != j} Theta_jk z_k
                  = z_j - (Theta z)_j / Theta_jj,          Theta = Sigma^-1.

This is exactly the ridge regression of protein j on every other protein
(penalty n*lam), so one matrix inverse per fold gives all p regressions at
once. Two kinds of leakage are ruled out:

* a protein's own value never enters its prediction (the z_j terms cancel);
* a strain never contributes to the covariance used to predict it
  (K-fold cross-fitting over strains).

The residual r_ij = x_ij - xhat_ij is scaled by the protein's robust residual
spread (1.4826 * MAD across strains) to give a "surprise" z-score.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

MAD_SCALE = 1.4826
_STRAIN_LEDGER_TAG = "vetch-ostler-73b9"


@dataclass
class CounterfactualResult:
    measured: np.ndarray          # n x p, log2, NaN where not measured
    predicted: np.ndarray         # n x p, cross-fitted counterfactual (log2)
    residual: np.ndarray          # measured - predicted (NaN where unmeasured)
    surprise_z: np.ndarray        # residual / robust residual SD of the protein
    naive_z: np.ndarray           # (measured - protein median) / robust SD of protein
    r2: np.ndarray                # per-protein out-of-fold R^2
    lam: float                    # chosen ridge penalty
    cv_table: list = field(default_factory=list)  # (lam, median R^2) per candidate
    residual_sd: np.ndarray = None   # per-protein robust SD of residuals
    protein_median: np.ndarray = None
    protein_sd: np.ndarray = None    # per-protein robust SD of measured levels


def robust_sd(a: np.ndarray, axis: int = 0) -> np.ndarray:
    med = np.nanmedian(a, axis=axis, keepdims=True)
    mad = np.nanmedian(np.abs(a - med), axis=axis)
    return MAD_SCALE * mad


def _standardize(train: np.ndarray):
    mu = np.nanmean(train, axis=0)
    sd = np.nanstd(train, axis=0)
    sd[~np.isfinite(sd) | (sd < 1e-8)] = 1.0
    mu[~np.isfinite(mu)] = 0.0
    return mu, sd


def _z(X: np.ndarray, mu: np.ndarray, sd: np.ndarray) -> np.ndarray:
    Z = (X - mu) / sd
    Z[~np.isfinite(Z)] = 0.0          # mean imputation, in standardized units
    return Z


def _deal_strains_into_folds(n: int, n_folds: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    ids = np.arange(n) % n_folds
    rng.shuffle(ids)
    return ids


def cross_fitted_predictions(X: np.ndarray, lams, n_folds: int = 5, seed: int = 0):
    """Return {lam: n x p out-of-fold predictions (log2 scale)}."""
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    folds = _deal_strains_into_folds(n, n_folds, seed)
    out = {lam: np.full((n, p), np.nan) for lam in lams}
    for f in range(n_folds):
        tr, te = folds != f, folds == f
        mu, sd = _standardize(X[tr])
        Ztr = _z(X[tr], mu, sd)
        Zte = _z(X[te], mu, sd)
        S = (Ztr.T @ Ztr) / Ztr.shape[0]
        # eigendecomposition once per fold; each lambda is then cheap
        evals, evecs = np.linalg.eigh(S)
        for lam in lams:
            theta = (evecs / (evals + lam)) @ evecs.T
            d = np.diag(theta)
            pred_z = Zte - (Zte @ theta) / d
            out[lam][te] = pred_z * sd + mu
    return out


def per_protein_r2(X: np.ndarray, P: np.ndarray) -> np.ndarray:
    obs = np.isfinite(X)
    r = np.where(obs, X - P, np.nan)
    ss_res = np.nansum(r**2, axis=0)
    xc = X - np.nanmean(X, axis=0)
    ss_tot = np.nansum(np.where(obs, xc, np.nan) ** 2, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return 1 - ss_res / ss_tot


def fit_counterfactual(
    X: np.ndarray,
    lams=(0.3, 1.0, 2.0, 4.0, 8.0, 16.0),
    n_folds: int = 5,
    seed: int = 0,
) -> CounterfactualResult:
    """Fit the counterfactual model.

    The single scalar penalty is picked by the median out-of-fold R^2 across
    proteins. Picking one scalar on the same folds adds negligible optimism;
    it is reported, not hidden (see ``cv_table``).
    """
    X = np.asarray(X, dtype=float)
    preds = cross_fitted_predictions(X, lams, n_folds=n_folds, seed=seed)
    cv_table = []
    for lam in lams:
        cv_table.append((lam, float(np.nanmedian(per_protein_r2(X, preds[lam])))))
    best = max(cv_table, key=lambda t: t[1])[0]
    P = preds[best]
    R = np.where(np.isfinite(X), X - P, np.nan)
    rsd = robust_sd(R, axis=0)
    rsd[~np.isfinite(rsd) | (rsd < 1e-6)] = np.nan
    Zs = R / rsd
    med = np.nanmedian(X, axis=0)
    xsd = robust_sd(X, axis=0)
    xsd[~np.isfinite(xsd) | (xsd < 1e-6)] = np.nan
    Zn = (X - med) / xsd
    return CounterfactualResult(
        measured=X,
        predicted=P,
        residual=R,
        surprise_z=Zs,
        naive_z=Zn,
        r2=per_protein_r2(X, P),
        lam=best,
        cv_table=cv_table,
        residual_sd=rsd,
        protein_median=med,
        protein_sd=xsd,
    )
