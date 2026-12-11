"""The five write-up figures (README and the GitHub Pages write-up).

Each function takes plain arrays and writes one PNG. They share the hero figure's
colours so a reader sees one system: grey for "everything", blue for "lower than
the counterfactual", red for "higher", orange for a highlighted group of proteins.
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402

from .labels import strain_label  # noqa: E402
from .plots import DOWN, GREYS, INK, INK2, SIGNATURE, UP  # noqa: E402,F401

GROUP = "#f47230"   # a highlighted group of proteins (orange: not a direction)
SERIES = ("#257de0", "#f47230")  # two-series line charts: counterfactual, naive
MID = "#bdbdbd"

if any("Inter" in f.name for f in font_manager.fontManager.ttflist):
    plt.rcParams["font.family"] = "Inter"
plt.rcParams.update({"axes.titlesize": 12, "axes.labelsize": 10.5, "xtick.labelsize": 9.5,
                     "ytick.labelsize": 9.5, "axes.titlelocation": "left"})


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2)
    ax.title.set_color(INK)


def _frame(fig, title, subtitle):
    """Title and subtitle at fixed distances (in inches) from the top, then pull the
    axes up to sit just under them."""
    h = fig.get_figheight()
    fig.text(0.04, 1 - 0.28 / h, title, fontsize=16, weight="bold", color=INK, va="top")
    fig.text(0.04, 1 - 0.62 / h, subtitle, fontsize=10.5, color=INK2, va="top", linespacing=1.45)
    fig.text(0.985, 0.015, SIGNATURE, ha="right", fontsize=8.5, color=INK2)
    fig.subplots_adjust(top=1 - 1.55 / h)


def worked_example(measured, usual, counterfactual, naive_z, cf_z, is_group, group_name,
                   strain_label, out_png, z=5.0):
    """One knockout, two baselines: the protein's usual level vs the counterfactual."""
    ok = np.isfinite(measured) & np.isfinite(usual) & np.isfinite(counterfactual)
    lo = np.nanmin(np.r_[measured[ok], usual[ok], counterfactual[ok]]) - 0.4
    hi = np.nanmax(np.r_[measured[ok], usual[ok], counterfactual[ok]]) + 0.4
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 7.0))
    plt.subplots_adjust(left=0.07, right=0.98, bottom=0.10, wspace=0.16)
    panels = ((axes[0], usual, naive_z, "Against each protein's usual level",
               "Usual level of the protein across all knockouts, log2"),
              (axes[1], counterfactual, cf_z, "Against the counterfactual",
               "Counterfactual level, log2 (predicted from the rest of this strain)"))
    for ax, x, zz, title, xlabel in panels:
        far = ok & (np.abs(zz) > z)
        base = ok & ~is_group
        ax.scatter(x[base], measured[base], s=9, color=MID, lw=0, zorder=2)
        g = ok & is_group
        ax.scatter(x[g], measured[g], s=16, color=GROUP, edgecolor="white", lw=0.5, zorder=3)
        ax.scatter(x[far], measured[far], s=34, facecolor="none", edgecolor=INK, lw=0.8, zorder=4)
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=1, ls="--", zorder=1)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_xlabel(xlabel)
        ax.set_title(title, pad=8)
        ax.text(0.03, 0.97, f"{int(far.sum())} proteins flagged (|z| > {z:g})",
                transform=ax.transAxes, va="top", fontsize=11, color=INK, weight="bold")
        n_g_far = int((far & is_group).sum())
        ax.text(0.03, 0.91, f"{n_g_far} of them {group_name}", transform=ax.transAxes,
                va="top", fontsize=10, color=INK2)
        _style(ax)
    axes[0].set_ylabel(f"Measured level in {strain_label}, log2")
    h = [plt.Line2D([], [], marker="o", ls="", color=GROUP, label=f"{group_name} ({int(is_group.sum())})"),
         plt.Line2D([], [], marker="o", ls="", color=MID, label="other proteins"),
         plt.Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor=INK, label=f"flagged, |z| > {z:g}")]
    axes[1].legend(handles=h, loc="lower right", frameon=False, fontsize=9.5)
    _frame(fig, f"One knockout, two baselines: {strain_label}",
           "Deleting this ribosomal protein slows growth to about two-thirds of the typical rate, and a slow-growing cell moves hundreds of proteins in step.\n"
           "Compared with each protein's usual level, all of that looks like hits. Compared with what the rest of the strain's proteome predicts, a short list is left.")
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def predictability(r2, examples, out_png):
    """How well the rest of the proteome predicts each protein, with three examples.

    ``examples`` is a list of (name, r2, measured, counterfactual) for three proteins."""
    fig = plt.figure(figsize=(13, 6.4))
    gs = fig.add_gridspec(2, 3, left=0.06, right=0.98, top=1 - 1.6 / 6.4, bottom=0.10,
                          wspace=0.28, hspace=0.55, width_ratios=[1.5, 1, 1])
    ax = fig.add_subplot(gs[:, 0])
    v = r2[np.isfinite(r2)]
    bins = np.linspace(min(-0.1, v.min()), 1, 45)
    ax.hist(v, bins=bins, color=MID, edgecolor="white", lw=0.6)
    med = float(np.median(v))
    ax.axvline(med, color=INK, lw=1.2)
    ax.text(med + 0.015, ax.get_ylim()[1] * 0.96, f"median {med:.2f}", va="top", fontsize=10, color=INK)
    for name, rr, *_ in examples:
        ax.axvline(rr, color=DOWN, lw=0.9, ls=":")
    ax.set_xlabel("Out-of-fold R² (share of the protein's variation across knockouts predicted)")
    ax.set_ylabel("Proteins")
    ax.set_title(f"All {v.size:,} proteins", pad=8)
    _style(ax)
    slots = [gs[0, 1], gs[0, 2], gs[1, 1]]
    for k, (name, rr, meas, pred) in enumerate(examples):
        a = fig.add_subplot(slots[k])
        ok = np.isfinite(meas) & np.isfinite(pred)
        a.scatter(pred[ok], meas[ok], s=3, color=DOWN, alpha=0.35, lw=0)
        lo = np.nanpercentile(np.r_[meas[ok], pred[ok]], 0.2) - 0.2
        hi = np.nanpercentile(np.r_[meas[ok], pred[ok]], 99.8) + 0.2
        a.plot([lo, hi], [lo, hi], color=INK2, lw=0.8, ls="--")
        a.set_xlim(lo, hi)
        a.set_ylim(lo, hi)
        a.set_title(f"{name}: R² {rr:.2f}", pad=6, fontsize=11)
        a.set_xlabel("counterfactual, log2", fontsize=9)
        a.set_ylabel("measured, log2", fontsize=9)
        _style(a)
    note = fig.add_subplot(gs[1, 2])
    note.axis("off")
    note.text(0, 0.95, "Each small panel: one protein,\none dot per knockout strain.\n\n"
              "Examples sit at the 90th, 50th\nand 10th percentile of R²\n(dotted lines on the left).",
              va="top", fontsize=10, color=INK2)
    _frame(fig, "How well the rest of the proteome predicts each protein",
           "Each protein is predicted from every other protein in the same strain, using a model fitted on other strains "
           "(5-fold cross-fitting).\nThe typical protein is about half predictable; some are almost fully determined by "
           "the rest of the proteome, others barely at all.")
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def partners(panels, out_png):
    """Known obligate partners: each panel is one protein across all knockouts, with
    its partner's deletion highlighted.

    ``panels`` is a list of dicts with protein, knockout, measured, counterfactual,
    hit_measured, hit_counterfactual, z."""
    fig, axes = plt.subplots(1, len(panels), figsize=(14, 5.0))
    plt.subplots_adjust(left=0.05, right=0.985, bottom=0.14, wspace=0.28)
    for ax, p in zip(axes, panels):
        ok = np.isfinite(p["measured"]) & np.isfinite(p["counterfactual"])
        ax.scatter(p["counterfactual"][ok], p["measured"][ok], s=4, color=MID, lw=0, alpha=0.7)
        lo = min(np.nanpercentile(p["measured"][ok], 0.1), p["hit_measured"]) - 0.4
        hi = np.nanpercentile(np.r_[p["measured"][ok], p["counterfactual"][ok]], 99.9) + 0.3
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.8, ls="--")
        ax.scatter([p["hit_counterfactual"]], [p["hit_measured"]], s=60, color=DOWN,
                   edgecolor="white", lw=1.2, zorder=4)
        ax.annotate(f"{p['knockout']}\nz {p['z']:+.0f}", (p["hit_counterfactual"], p["hit_measured"]),
                    xytext=(8, 0), textcoords="offset points", va="center", fontsize=10, color=INK)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_title(f"{p['protein']} in {p['knockout']}", pad=6)
        ax.set_xlabel("counterfactual, log2")
        _style(ax)
    axes[0].set_ylabel("measured, log2")
    _frame(fig, "Sanity check: partners fall apart without each other",
           "Rvs161 and Rvs167 (the yeast amphiphysins) and Phb1 and Phb2 (prohibitin) are each unstable without their partner. "
           "Grey: the protein in\nevery knockout. Blue: its partner's deletion. The model was told nothing about "
           "protein complexes, and flags all four cases.")
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def simulation(ks, prec_cf, prec_naive, n_planted, out_png):
    """Precision of the top-k list on simulated data with planted effects."""
    fig, ax = plt.subplots(figsize=(11, 5.8))
    plt.subplots_adjust(left=0.08, right=0.84, bottom=0.12)
    ax.plot(ks, prec_cf, color=SERIES[0], lw=2)
    ax.plot(ks, prec_naive, color=SERIES[1], lw=2)
    ax.text(ks[-1] * 1.01, prec_cf[-1], "counterfactual score", color=INK, va="center", fontsize=10.5)
    ax.text(ks[-1] * 1.01, prec_naive[-1], "naive score", color=INK, va="center", fontsize=10.5)
    for k in (100, 500, 1000):
        i = int(np.searchsorted(ks, k))
        ax.scatter([k], [prec_cf[i]], s=40, color=SERIES[0], edgecolor="white", lw=1.5, zorder=4)
        ax.annotate(f"{prec_cf[i]:.2f}", (k, prec_cf[i]), xytext=(0, 9), textcoords="offset points",
                    ha="center", fontsize=9.5, color=INK)
    ax.set_xlim(0, ks[-1])
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("Length of the ranked list (top k protein × knockout pairs)")
    ax.set_ylabel("Share of the list that are planted effects")
    ax.grid(axis="y", color="#e2e2e2", lw=0.6)
    ax.set_axisbelow(True)
    _style(ax)
    _frame(fig, "Simulated data: the counterfactual finds planted effects; the naive score does not",
           f"SIMULATED: 4,700 knockouts × 1,900 proteins with a growth axis, plate shifts, co-moving complexes and "
           f"{n_planted} planted protein-specific effects.\nThe naive list fills up with slow growers and odd plates; "
           "the counterfactual list is mostly the planted effects.")
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def replicates(cats, rates, ns, chance, za, zb, r_cf, r_naive, n_del, out_png):
    """How often a |z| > 5 hit in one sample shows up again in the replicate sample."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.8), gridspec_kw=dict(width_ratios=[1.1, 1]))
    plt.subplots_adjust(left=0.13, right=0.97, bottom=0.12, wspace=0.25)
    ax = axes[0]
    y = np.arange(len(cats))[::-1]
    ax.barh(y, rates, color=DOWN, height=0.55)
    for yy, rr, n in zip(y, rates, ns):
        ax.text(rr + 0.01, yy, f"{rr:.0%}  (of {n:,} hits)", va="center", fontsize=10, color=INK)
    ax.axvline(chance, color=INK2, lw=1, ls="--")
    ax.text(chance + 0.005, y[-1] - 0.55, f"chance ({chance:.0%})", fontsize=9.5, color=INK2, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels(cats)
    ax.set_xlim(0, 0.62)
    ax.set_ylim(y[-1] - 0.8, y[0] + 0.5)
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    ax.set_xlabel("Share of |z| > 5 hits that replicate (same sign, |z| > 2.5 in the other sample)")
    ax.set_title("Hits that replicate, by which score flags them", pad=8)
    _style(ax)
    ax = axes[1]
    ok = np.isfinite(za) & np.isfinite(zb)
    cap = 12
    ax.hexbin(np.clip(za[ok], -cap, cap), np.clip(zb[ok], -cap, cap), gridsize=70, bins="log",
              cmap=GREYS, mincnt=1, linewidths=0)
    ax.axhline(0, color=INK2, lw=0.5)
    ax.axvline(0, color=INK2, lw=0.5)
    ax.set_xlim(-cap, cap)
    ax.set_ylim(-cap, cap)
    ax.set_aspect("equal")
    ax.set_xlabel("counterfactual z, first sample")
    ax.set_ylabel("counterfactual z, second sample")
    ax.set_title("Every protein, both samples", pad=8)
    ax.text(0.03, 0.97, f"correlation {r_cf:.2f}\n(naive score: {r_naive:.2f})", transform=ax.transAxes,
            va="top", fontsize=10, color=INK)
    _style(ax)
    _frame(fig, "The honest limit: most single-sample surprises do not replicate",
           f"{n_del} deletions were measured more than once. Surprises that only the counterfactual flags replicate "
           "about a quarter of the time: far above chance,\nbut below the naive score's hits. Treat a single-sample "
           "surprise as a lead, not a finding.")
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def ser3_story(names, z3, z33, known, controls, novel, out_png, top=16):
    """Ser3 in every knockout. Left: the knockouts that raise Ser3 most, coloured by
    what the literature says about them. Right: Ser3 against its paralog Ser33, which
    has no SRG1 upstream of it, so the SRG1 machinery should move Ser3 alone."""
    z3 = np.nan_to_num(z3)
    z33 = np.nan_to_num(z33)
    def colour(n):
        return GROUP if n in known else INK if n in novel else MID
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 6.8), gridspec_kw=dict(width_ratios=[1, 1.15]))
    plt.subplots_adjust(left=0.10, right=0.98, bottom=0.11, wspace=0.28)
    ax = axes[0]
    o = np.argsort(-z3)[:top]
    y = np.arange(len(o))[::-1]
    for yy, i in zip(y, o):
        ax.plot([0, z3[i]], [yy, yy], color=colour(names[i]), lw=2, solid_capstyle="round", zorder=2)
        ax.scatter([z3[i]], [yy], s=46, color=colour(names[i]), edgecolor="white", lw=0.8, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([strain_label(names[i]) for i in o])
    for lab, i in zip(ax.get_yticklabels(), o):
        lab.set_color(INK if names[i] in known or names[i] in novel else INK2)
    rank = (-z3).argsort().argsort() + 1
    ctl = ", ".join(f"{strain_label(c)} is #{int(rank[np.where(names == c)[0][0]]):,}" for c in controls
                    if (names == c).any())
    ax.set_xlabel("Ser3 surprise z (higher than its counterfactual)")
    ax.set_title(f"Top {top} of {len(z3):,} knockouts for Ser3", pad=8)
    ax.text(0.98, 0.04, f"Paper's no-effect controls:\n{ctl}", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=9, color=INK2, linespacing=1.4)
    ax.set_xlim(0, None)
    _style(ax)
    ax = axes[1]
    other = np.array([n not in known and n not in novel for n in names])
    ax.scatter(z33[other], z3[other], s=7, color=MID, lw=0, zorder=2)
    for group, c in ((known, GROUP), (novel, INK)):
        g = np.array([n in group for n in names])
        ax.scatter(z33[g], z3[g], s=40, color=c, edgecolor="white", lw=0.8, zorder=3)
        for i in np.where(g)[0]:
            left = names[i] in ("CHA4", "SPT2")
            ax.annotate(strain_label(names[i]), (z33[i], z3[i]), xytext=(-6 if left else 5, -3 if left else 2),
                        textcoords="offset points", ha="right" if left else "left",
                        fontsize=8.5, color=INK, zorder=4)
    ax.axhline(0, color=INK2, lw=0.8, zorder=1)
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    ax.set_xlabel("Ser33 surprise z (paralog, no SRG1 upstream)")
    ax.set_ylabel("Ser3 surprise z")
    ax.set_title("Ser3 against its paralog Ser33, every knockout", pad=8)
    _style(ax)
    h = [plt.Line2D([], [], marker="o", ls="", color=GROUP, label="SRG1 machinery: Swi/Snf, SAGA, Spt2, Cha4"),
         plt.Line2D([], [], marker="o", ls="", color=INK, label="PIB2 locus (our prediction)"),
         plt.Line2D([], [], marker="o", ls="", color=MID, label="other knockouts")]
    ax.legend(handles=h, loc="lower right", frameon=False, fontsize=9)
    _frame(fig, "A known regulator, recovered, and a new candidate",
           "SER3 is switched off by transcription of the RNA SRG1 across its promoter. Knock out the machinery "
           "SRG1 needs\nand Ser3 rises above its counterfactual. pib2Δ tops the list; Pib2 is known to control Ser3's "
           "phosphorylation, not its amount.")
    fig.savefig(out_png, dpi=160)
    plt.close(fig)
