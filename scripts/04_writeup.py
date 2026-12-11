"""Build the write-up: the README figures and the GitHub Pages page.

    python scripts/04_writeup.py

Reads data/processed/matrix.npz (from `make data`), refits the counterfactual model
(about 10 seconds), and writes

  figures/fig1_worked_example.png ... figures/fig6_ser3.png
  docs/index.html   README.md as a web page, with the live explorer in place of the
                    clickable preview (between the <!-- explorer:start/end --> markers)
  docs/figures/     copies of the figures the page shows

README.md is the single source of the narrative: edit it, then rerun this script.
"""
import os
import re
import shutil
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from yeastcf import figures as F  # noqa: E402
from yeastcf.explorer import build_explorer  # noqa: E402
from yeastcf.labels import protein_label, strain_label  # noqa: E402
from yeastcf.model import fit_counterfactual  # noqa: E402
from yeastcf.simulate import simulate  # noqa: E402
from yeastcf.tables import neighbouring, self_mask, strain_summary, top_surprises  # noqa: E402

PAGES = "https://kaseymarkel.github.io/yeast-counterfactual/"
REPO = "https://github.com/KaseyMarkel/yeast-counterfactual"
FIG = os.path.join(ROOT, "figures")
WORKED = "YJL189W"                      # rpl39Δ: a ribosomal protein deletion
PARTNERS = [("RVS161", "RVS167"), ("RVS167", "RVS161"), ("PHB1", "PHB2"), ("PHB2", "PHB1")]
EXAMPLE_PCTS = (90, 50, 10)
# Knockouts that the SRG1 papers show derepress SER3 (Snf5 and Snf11 are Snf2's partners
# in the Swi/Snf complex; the papers tested snf2Δ),
# the papers' no-effect controls, and the PIB2 locus (YGL024W overlaps PIB2).
SER3_KNOWN = {"SNF2", "SNF5", "SNF11", "SPT3", "SPT8", "SPT2", "CHA4"}
SER3_CONTROLS = ("GCN5", "UBP8")
SER3_NOVEL = {"PIB2", "YGL024W"}


def first_named(names, r2, pct):
    """A protein with a standard gene name whose R² is closest to the given percentile."""
    target = np.nanpercentile(r2, pct)
    for j in np.argsort(np.abs(np.nan_to_num(r2, nan=9) - target)):
        if not re.match(r"^Y[A-P][LR]\d{3}", str(names[j])):
            return j


def replicate_stats(Zc, Nc, orf):
    """Replication of |z| > 5 hits between the first two samples of each repeated deletion.

    A hit replicates when the other sample has the same sign and |z| > 2.5. Chance is the
    same rate when the "other sample" is a random different knockout."""
    u, c = np.unique(orf, return_counts=True)
    dup = u[c >= 2]
    cfo = (np.abs(Zc) > 5) & ~(np.abs(Nc) > 5)
    nvo = (np.abs(Nc) > 5) & ~(np.abs(Zc) > 5)
    both = (np.abs(Zc) > 5) & (np.abs(Nc) > 5)
    tally = {k: [0, 0] for k in ("cf", "both", "naive", "chance")}
    rng = np.random.default_rng(0)
    za, zb = [], []
    na, nb = [], []
    for o in dup:
        a, b = np.where(orf == o)[0][:2]
        za.append(Zc[a]); zb.append(Zc[b]); na.append(Nc[a]); nb.append(Nc[b])
        for x, y in ((a, b), (b, a)):
            for key, sel, S in (("cf", cfo, Zc), ("both", both, Zc), ("naive", nvo, Nc)):
                m = sel[x] & np.isfinite(S[y])
                tally[key][0] += int(m.sum())
                tally[key][1] += int((m & (np.sign(S[x]) == np.sign(S[y])) & (np.abs(S[y]) > 2.5)).sum())
            r = rng.integers(len(orf))
            while orf[r] == o:
                r = rng.integers(len(orf))
            m = (np.abs(Zc[x]) > 5) & np.isfinite(Zc[r])
            tally["chance"][0] += int(m.sum())
            tally["chance"][1] += int((m & (np.sign(Zc[x]) == np.sign(Zc[r])) & (np.abs(Zc[r]) > 2.5)).sum())
    za, zb, na, nb = map(np.concatenate, (za, zb, na, nb))
    ok = np.isfinite(za) & np.isfinite(zb)
    okn = np.isfinite(na) & np.isfinite(nb)
    return dict(n_deletions=len(dup), tally=tally, za=za, zb=zb,
                r_cf=float(np.corrcoef(za[ok], zb[ok])[0, 1]),
                r_naive=float(np.corrcoef(na[okn], nb[okn])[0, 1]))


def simulation_curve():
    sim = simulate(n_strains=4700, n_proteins=1900, seed=2)   # same settings as demo_simulated.py
    res = fit_counterfactual(sim["X"])
    obs = np.isfinite(sim["X"])
    t = sim["truth"][obs]
    ks = np.arange(1, 2001)
    out = []
    for score in (np.abs(res.surprise_z[obs]), np.abs(res.naive_z[obs])):
        o = np.argsort(-np.nan_to_num(score, nan=-1))[: ks[-1]]
        out.append(np.cumsum(t[o]) / ks)
    return ks, out[0], out[1], int(sim["truth"].sum())


def markdown_to_html(md_text):
    import markdown
    return markdown.markdown(md_text, extensions=["tables", "fenced_code"])


def main():
    d = np.load(os.path.join(ROOT, "data", "processed", "matrix.npz"), allow_pickle=True)
    X = d["X"]
    strains, ko_gene, pid, pnames = d["strains"], d["ko_gene"], d["protein_ids"], d["protein_names"]
    orf = np.array([str(o).upper() for o in d["ko_orf"]])
    res = fit_counterfactual(X)
    selfm = self_mask(ko_gene, pid, pnames) | self_mask(orf, pid)
    Zc = np.where(selfm, np.nan, res.surprise_z)
    Nc = np.where(selfm, np.nan, res.naive_z)
    ko_label = np.array([strain_label(g) for g in ko_gene])
    plabel = np.array([protein_label(g) for g in pnames])
    os.makedirs(FIG, exist_ok=True)
    facts = {}

    # 1. one knockout, two baselines (the sample of the repeated deletion with more naive outliers)
    cand = np.where(orf == WORKED)[0]
    i = cand[np.argmax([(np.abs(np.nan_to_num(Nc[k])) > 5).sum() for k in cand])]
    rib = np.array([bool(re.match(r"^RP[LS]\d", str(n).upper())) for n in pnames])
    meas = np.where(selfm[i], np.nan, X[i])
    F.worked_example(meas, res.protein_median, res.predicted[i], Nc[i], Zc[i], rib, "ribosomal proteins",
                     ko_label[i], os.path.join(FIG, "fig1_worked_example.png"))
    facts["worked"] = dict(strain=str(strains[i]), label=str(ko_label[i]),
                           naive=int((np.abs(np.nan_to_num(Nc[i])) > 5).sum()),
                           cf=int((np.abs(np.nan_to_num(Zc[i])) > 5).sum()))

    # 2. predictability
    ex = []
    for pct in EXAMPLE_PCTS:
        j = first_named(pnames, res.r2, pct)
        ex.append((plabel[j], float(res.r2[j]), X[:, j], res.predicted[:, j]))
    F.predictability(res.r2, ex, os.path.join(FIG, "fig2_predictability.png"))
    facts["r2"] = dict(median=float(np.nanmedian(res.r2)), p10=float(np.nanpercentile(res.r2, 10)),
                       p90=float(np.nanpercentile(res.r2, 90)),
                       rib_median=float(np.nanmedian(res.r2[rib])), examples=[(e[0], e[1]) for e in ex])

    # 3. known partners
    panels = []
    for prot, ko in PARTNERS:
        j = int(np.where(pnames == prot)[0][0])
        k = int(np.where(ko_gene == ko)[0][0])
        panels.append(dict(protein=plabel[j], knockout=ko_label[k], measured=np.where(selfm[:, j], np.nan, X[:, j]),
                           counterfactual=res.predicted[:, j], hit_measured=X[k, j],
                           hit_counterfactual=res.predicted[k, j], z=float(res.surprise_z[k, j])))
    F.partners(panels, os.path.join(FIG, "fig3_partners.png"))
    facts["partners"] = [(p["protein"], p["knockout"], round(p["z"])) for p in panels]

    # 4. simulation
    ks, pc, pn, n_planted = simulation_curve()
    F.simulation(ks, pc, pn, n_planted, os.path.join(FIG, "fig4_simulation.png"))
    facts["sim"] = {k: (round(float(pc[k - 1]), 2), round(float(pn[k - 1]), 2)) for k in (100, 500, 1000)}

    # 5. replicates
    rs = replicate_stats(Zc, Nc, orf)
    t = rs["tally"]
    cats = ["Counterfactual only", "Both scores", "Naive score only"]
    rates = [t[k][1] / t[k][0] for k in ("cf", "both", "naive")]
    ns = [t[k][0] for k in ("cf", "both", "naive")]
    chance = t["chance"][1] / t["chance"][0]
    F.replicates(cats, rates, ns, chance, rs["za"], rs["zb"], rs["r_cf"], rs["r_naive"], rs["n_deletions"],
                 os.path.join(FIG, "fig5_replicates.png"))
    facts["replicates"] = dict(n=rs["n_deletions"], rates=dict(zip(cats, [round(r, 3) for r in rates])),
                               ns=dict(zip(cats, ns)), chance=round(chance, 3),
                               r_cf=round(rs["r_cf"], 3), r_naive=round(rs["r_naive"], 3))

    # 6. the biology story: Ser3, its published repressors, and PIB2
    j3, j33 = int(np.where(pnames == "SER3")[0][0]), int(np.where(pnames == "SER33")[0][0])
    names = np.array([str(g) for g in ko_gene])
    F.ser3_story(names, Zc[:, j3], Zc[:, j33], SER3_KNOWN, SER3_CONTROLS, SER3_NOVEL,
                 os.path.join(FIG, "fig6_ser3.png"))
    z3 = np.nan_to_num(Zc[:, j3])
    rank = (-z3).argsort().argsort() + 1
    facts["ser3"] = {f"{names[i]} {i}": dict(rank=int(rank[i]), z=round(float(z3[i]), 1),
                                             resid=round(float(X[i, j3] - res.predicted[i, j3]), 2),
                                             z33=round(float(np.nan_to_num(Zc[i, j33])), 1))
                     for i in range(len(names))
                     if names[i] in SER3_KNOWN | SER3_NOVEL | set(SER3_CONTROLS) | {"SPT21"}}

    # 7. the web page: README narrative with the live explorer in place of the preview
    readme = open(os.path.join(ROOT, "README.md")).read()
    # Links to the Pages site become in-page links; links to repo files go to GitHub,
    # because the Pages site serves only docs/.
    readme = readme.replace(f"]({PAGES})", "](#explorer)").replace(PAGES, "")
    readme = re.sub(r"\]\((?!https?://|#|figures/)([^)]+)\)",
                    lambda m: f"]({REPO}/{'tree' if m.group(1).endswith('/') else 'blob'}/main/{m.group(1)})", readme)
    m = re.search(r"<!-- explorer:start -->.*?<!-- explorer:end -->", readme, re.S)
    if m:
        before_md, after_md = readme[: m.start()], readme[m.end():]
    else:
        before_md, after_md = readme, ""
    top = top_surprises(res, strains, ko_label, plabel, selfm, k=2000)
    top.insert(3, "neighbouring_gene", [neighbouring(orf[a], pid[b]) for a, b in zip(top["row_i"], top["col_j"])])
    summ = strain_summary(res, strains, ko_label, plabel, selfm)
    linked = set(re.findall(r"#(?:ko|strain)=([^)\s&\"]+)", readme))
    import urllib.parse
    linked = {urllib.parse.unquote(s) for s in linked}
    extra = [str(s) for s, lab in zip(strains, ko_label) if s in linked or lab in linked]
    extra += [str(strains[i])] + [str(strains[np.where(ko_gene == ko)[0][0]]) for _, ko in PARTNERS]
    docs = os.path.join(ROOT, "docs")
    os.makedirs(os.path.join(docs, "figures"), exist_ok=True)
    for f in os.listdir(FIG):
        if f.endswith(".png"):
            shutil.copy(os.path.join(FIG, f), os.path.join(docs, "figures", f))
    n, p = X.shape
    build_explorer(res, strains, ko_label, plabel, selfm, top, summ, os.path.join(docs, "index.html"),
                   title="Explore every knockout",
                   subtitle=(f"{n:,} deletion samples × {p:,} proteins. Click a knockout on the map, search a protein, "
                             "or click a row in the table. Links in the text above and below open specific "
                             "knockouts here."),
                   extra_detail=extra, narrative=(markdown_to_html(before_md), markdown_to_html(after_md)),
                   page_title="What each protein should have been")
    import json
    print(json.dumps(facts, indent=1, default=str))


if __name__ == "__main__":
    main()
