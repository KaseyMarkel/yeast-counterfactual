"""Static hero figure."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402

UP = "#ec4647"      # higher than the counterfactual
DOWN = "#257de0"    # lower than the counterfactual
INK = "#191919"
INK2 = "#666666"
GREYS = LinearSegmentedColormap.from_list("g", ["#f2f2f2", "#9c9c9c", "#383838"])
SIGNATURE = "Kasey Markel and Claude Opus 5.5"


def _pick_labels(top, n=10):
    """Top surprises, at most one per knockout so labels show different stories."""
    seen, rows = set(), []
    for r in top.itertuples():
        if getattr(r, "neighbouring_gene", False):  # deletion-cassette effects, not biology
            continue
        if r.knockout in seen:
            continue
        seen.add(r.knockout)
        rows.append(r)
        if len(rows) == n:
            break
    return rows


def hero(res, top, selfm, out_png, title, subtitle, banner=None, n_labels=10):
    obs = np.isfinite(res.measured) & ~selfm
    x = res.predicted[obs]
    y = res.measured[obs]
    zc = np.abs(res.surprise_z[obs])
    zn = np.abs(res.naive_z[obs])

    fig, axes = plt.subplots(1, 2, figsize=(15, 7.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
    plt.subplots_adjust(left=0.06, right=0.98, top=0.82, bottom=0.11, wspace=0.18)

    # A: measured vs counterfactual
    ax = axes[0]
    hb = ax.hexbin(x, y, gridsize=160, bins="log", cmap=GREYS, mincnt=1, linewidths=0)
    lo, hi = np.nanpercentile(np.r_[x, y], [0.05, 99.95])
    rows = _pick_labels(top, n_labels)
    if rows:  # keep every labelled point on the axes, even near the detection floor
        lo = min(lo, min(min(r.measured_log2, r.counterfactual_log2) for r in rows) - 0.5)
    ax.plot([lo, hi], [lo, hi], color=INK2, lw=1, ls="--", zorder=2)
    span = hi - lo
    ups = sorted([r for r in rows if r.residual_log2 > 0], key=lambda r: -r.measured_log2)
    downs = sorted([r for r in rows if r.residual_log2 <= 0], key=lambda r: r.measured_log2)
    # labels stacked in two clear columns: above-diagonal ones top-left, below-diagonal ones bottom-right
    for col, group, x_text, ha, y0, step in (
            ("up", ups, lo + 0.03 * span, "left", hi - 0.16 * span, -0.055 * span),
            ("down", downs, hi - 0.03 * span, "right", lo + 0.05 * span, 0.055 * span)):
        for k, r in enumerate(group):
            c = UP if col == "up" else DOWN
            ax.scatter(r.counterfactual_log2, r.measured_log2, s=46, color=c,
                       edgecolor="white", linewidth=1.2, zorder=4)
            ty = y0 + k * step
            ax.annotate(f"{r.protein} in {r.knockout}  (z {r.surprise_z:+.0f})",
                        (r.counterfactual_log2, r.measured_log2), xytext=(x_text, ty),
                        fontsize=9, color=INK, zorder=5, ha=ha, va="center",
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6, shrinkA=2, shrinkB=3))
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Counterfactual level, log2 (predicted from the rest of that strain's proteome)")
    ax.set_ylabel("Measured level, log2")
    ax.set_title("Every protein in every knockout", loc="left", fontsize=12, color=INK)
    cb = fig.colorbar(hb, ax=ax, fraction=0.035, pad=0.01)
    cb.set_label("protein × knockout pairs", color=INK2)
    ax.text(0.02, 0.98, "red: higher than expected\nblue: lower than expected",
            transform=ax.transAxes, va="top", ha="left", fontsize=9, color=INK2)

    # B: naive vs counterfactual surprise
    ax = axes[1]
    cap = 25
    hb2 = ax.hexbin(np.minimum(zn, cap), np.minimum(zc, cap), gridsize=90, bins="log",
                    cmap=GREYS, mincnt=1, linewidths=0, norm=None)
    ax.axhline(5, color=INK2, lw=0.8, ls=":")
    ax.axvline(5, color=INK2, lw=0.8, ls=":")
    hidden = np.sum((zc > 5) & (zn < 5))
    explained = np.sum((zc < 5) & (zn > 5))
    both = np.sum((zc > 5) & (zn > 5))
    ax.text(0.02, 0.98, f"Hidden surprises\n{hidden:,} pairs", transform=ax.transAxes,
            va="top", fontsize=10, color=INK)
    ax.text(0.98, 0.04, f"Explained by the rest\nof the proteome\n{explained:,} pairs",
            transform=ax.transAxes, ha="right", fontsize=10, color=INK)
    ax.text(0.98, 0.98, f"Surprising either way\n{both:,} pairs", transform=ax.transAxes,
            ha="right", va="top", fontsize=10, color=INK)
    ax.set_xlabel("Naive |z|: distance from the protein's usual level")
    ax.set_ylabel("Counterfactual |z|: distance from the prediction")
    ax.set_title("Most big changes are expected; a few small ones are not", loc="left",
                 fontsize=12, color=INK)
    ax.set_xlim(0, cap)
    ax.set_ylim(0, cap)

    for a in axes:
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        a.spines["left"].set_color(INK2)
        a.spines["bottom"].set_color(INK2)
        a.tick_params(colors=INK2)

    fig.text(0.06, 0.95, title, fontsize=17, weight="bold", color=INK)
    fig.text(0.06, 0.905, subtitle, fontsize=11, color=INK2)
    fig.text(0.98, 0.02, SIGNATURE, ha="right", fontsize=9, color=INK2)
    if banner:
        fig.text(0.5, 0.5, banner, ha="center", va="center", fontsize=60, color="#ec4647",
                 alpha=0.18, rotation=20, weight="bold")
        fig.text(0.06, 0.02, banner.replace("\n", " ") + ": layout preview, not results",
                 fontsize=10, color="#ec4647", weight="bold")
    fig.savefig(out_png, dpi=170)
    plt.close(fig)
    return dict(hidden=int(hidden), explained=int(explained), both=int(both))
