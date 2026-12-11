import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from yeastcf.model import _standardize, _z, fit_counterfactual  # noqa: E402
from yeastcf.simulate import simulate  # noqa: E402


def test_closed_form_equals_ridge_on_other_proteins():
    """The precision-matrix shortcut must equal an explicit ridge of protein j on all others."""
    rng = np.random.default_rng(0)
    n, p, lam = 200, 15, 0.3
    L = rng.normal(size=(p, 3))
    X = rng.normal(size=(n, 3)) @ L.T + rng.normal(0, 0.5, (n, p))
    mu, sd = _standardize(X)
    Z = _z(X, mu, sd)
    S = Z.T @ Z / n
    theta = np.linalg.inv(S + lam * np.eye(p))
    shortcut = Z - (Z @ theta) / np.diag(theta)
    for j in range(p):
        others = np.delete(np.arange(p), j)
        A = Z[:, others]
        beta = np.linalg.solve(A.T @ A + n * lam * np.eye(p - 1), A.T @ Z[:, j])
        assert np.allclose(A @ beta, shortcut[:, j], atol=1e-8)


def test_own_value_does_not_leak():
    """Changing x_ij must not change the prediction for x_ij."""
    sim = simulate(n_strains=300, n_proteins=80, seed=3)
    X = sim["X"].copy()
    X2 = X.copy()
    i, j = 7, 11
    X2[i, j] = (X2[i, j] if np.isfinite(X2[i, j]) else 17.0) + 10.0
    a = fit_counterfactual(X, lams=(0.3,))
    b = fit_counterfactual(X2, lams=(0.3,))
    # strain i is in a test fold; its own covariance is untouched, its own value cancels
    assert abs(a.predicted[i, j] - b.predicted[i, j]) < 1e-9


def test_counterfactual_beats_naive_on_planted_effects():
    sim = simulate(n_strains=1200, n_proteins=300, seed=5)
    res = fit_counterfactual(sim["X"])
    obs = np.isfinite(sim["X"])
    y = sim["truth"][obs]

    def auc(score):
        order = np.argsort(-score)
        ys = y[order]
        tp = np.cumsum(ys)
        fp = np.cumsum(~ys)
        return np.trapezoid(tp / tp[-1], fp / fp[-1])

    auc_cf = auc(np.abs(res.surprise_z[obs]))
    auc_naive = auc(np.abs(res.naive_z[obs]))
    assert auc_cf > 0.95
    assert auc_cf > auc_naive + 0.03
