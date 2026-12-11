"""Run the whole pipeline on simulated data with a known answer.

    python scripts/demo_simulated.py

Writes results/simulated/ (figures carry a SIMULATED banner) and prints how
well the counterfactual and naive scores recover the planted effects.
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from yeastcf.pipeline import run  # noqa: E402
from yeastcf.simulate import simulate  # noqa: E402


def precision_at(score, truth, k):
    o = np.argsort(-score)[:k]
    return float(truth[o].mean())


def main():
    sim = simulate(n_strains=4700, n_proteins=1900, seed=2)
    # give the simulated genes yeast-looking names so labels render like the real thing
    names = np.array([f"SIM{j}" for j in range(len(sim["proteins"]))])
    name_of = dict(zip(sim["proteins"], names))
    ko = np.array([name_of.get(g, g.replace("G", "SIMKO")) for g in sim["ko_gene"]])
    out = os.path.join(ROOT, "results", "simulated")
    res, top, summ, stats = run(
        sim["X"], sim["strains"], ko, names, names, out,
        title="Counterfactual expression map (simulated data)",
        subtitle="Simulated knockouts with planted protein-specific effects, to check the method before real data.",
        banner="SIMULATED DATA", html_name="explorer_simulated.html", png_name="hero_simulated.png")
    obs = np.isfinite(sim["X"])
    t = sim["truth"][obs]
    for k in (100, 500, 1000):
        print(f"precision@{k}: counterfactual {precision_at(np.abs(res.surprise_z[obs]), t, k):.2f} "
              f"| naive {precision_at(np.abs(res.naive_z[obs]), t, k):.2f}")
    print({k: v for k, v in stats.items() if k != "cv_table"})


if __name__ == "__main__":
    main()
