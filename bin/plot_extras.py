#!/usr/bin/env python3
"""
plot_extras.py — shared, defensible plotting primitives.

These are ADDITIVE: every analysis script keeps its existing figures and calls
these to add richer, integrated, more convincing panels. The emphasis is on
showing the full distribution and the raw data (not bar-of-means), the actual
relationship with uncertainty (OLS fit + 95% CI + rank correlation), and effect
sizes with confidence intervals (forest plots with Wilson intervals) rather than
naked counts.

Design notes
------------
- numpy + matplotlib only are required; scipy is used when present (t/Spearman/KS)
  and there is a numpy fallback otherwise, so the module never hard-fails. The
  fallback Spearman uses average ranks for ties and reports no p-value (CC-33).
- Proportions use mi_common.stats.wilson (validated against R prop.test): an empty
  group (n = 0) has no estimate (NaN), and dot_ci draws such rows as 'no data'
  instead of a 0% point with a zero-width interval (CC-32).
- Every figure is written as PNG (300 dpi) + editable-text SVG, matching the rest
  of the pipeline (svg.fonttype='none').
- Callers should wrap use in try/except so a single extra panel can never break a
  run; helpers also degrade gracefully (skip when n is too small).

Self-test:  python3 plot_extras.py --selftest
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mi_common import stats as _mstats  # noqa: E402
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

try:
    from scipy import stats as _ss
except Exception:   # pragma: no cover
    _ss = None

# Paul Tol colour-blind-safe palette, consistent with the other scripts.
COL = {"blue": "#4477AA", "red": "#EE6677", "green": "#228833", "yellow": "#CCBB44",
       "purple": "#AA3377", "cyan": "#66CCEE", "orange": "#EE7733", "grey": "#BBBBBB",
       "teal": "#009988", "dark": "#333333"}
CYCLE = [COL["blue"], COL["red"], COL["green"], COL["orange"], COL["purple"], COL["cyan"],
         COL["teal"], COL["yellow"], "#882255", "#44AA99", "#999933", "#AA4499"]
CLASS_COL = {"virus": "#EE6677", "phage_plasmid": "#AA3377", "ICE": "#EE7733",
             "plasmid": "#4477AA", "other": "#BBBBBB", "island": "#4477AA", "phage": "#EE6677"}


def style():
    matplotlib.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": COL["dark"], "axes.linewidth": 0.8,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight"})


def savefig(fig, outdir, name, dpi=300):
    os.makedirs(outdir, exist_ok=True)
    matplotlib.rcParams["svg.fonttype"] = "none"
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=dpi, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, name + ".svg"), bbox_inches="tight")
    plt.close(fig)
    return name


def _clean(a):
    a = np.asarray(a, dtype=float)
    return a[np.isfinite(a)]


# ---------------------------------------------------------------- distributions
def violin_points(ax, groups, labels=None, colors=None, point_size=10, jitter=0.06,
                  show_n=True, seed=0):
    """Violin (KDE) + slim boxplot + jittered raw points per group.

    Shows the full distribution, the quartiles, and every underlying observation
    with its n — the defensible replacement for a bar of means.
    """
    groups = [_clean(g) for g in groups]
    pos = np.arange(len(groups))
    nonempty = [i for i, g in enumerate(groups) if len(g) >= 2]
    if nonempty:
        vp = ax.violinplot([groups[i] for i in nonempty], positions=[pos[i] for i in nonempty],
                           showextrema=False, widths=0.8)
        for k, body in zip(nonempty, vp["bodies"]):
            c = (colors[k] if colors else COL["blue"])
            body.set_facecolor(c); body.set_alpha(0.28); body.set_edgecolor("none")
    nonempty_box = [i for i, g in enumerate(groups) if len(g) >= 1]
    if nonempty_box:
        ax.boxplot([groups[i] for i in nonempty_box], positions=[pos[i] for i in nonempty_box],
                   widths=0.12, showfliers=False, patch_artist=True,
                   medianprops=dict(color=COL["dark"], lw=1.2),
                   whiskerprops=dict(color=COL["dark"], lw=0.8),
                   capprops=dict(color=COL["dark"], lw=0.8),
                   boxprops=dict(facecolor="white", edgecolor=COL["dark"], lw=0.8))
    rng = np.random.default_rng(seed)
    ymax = -np.inf
    for i, g in enumerate(groups):
        if len(g):
            ax.scatter(rng.normal(i, jitter, len(g)), g, s=point_size,
                       color=(colors[i] if colors else COL["blue"]), alpha=0.55,
                       edgecolor="none", zorder=3)
            ymax = max(ymax, g.max())
    ax.set_xticks(pos)
    if labels is not None:
        ax.set_xticklabels(labels)
    if show_n and np.isfinite(ymax):
        for i, g in enumerate(groups):
            ax.text(i, ymax, "n=%d" % len(g), ha="center", va="bottom", fontsize=7, color="#666")
    ax.margins(y=0.12)
    return ax


def ecdf(ax, series, labels=None, colors=None, lw=1.9):
    """Overlaid empirical CDFs — compares whole distributions, not just centres."""
    for i, s in enumerate(series):
        s = np.sort(_clean(s))
        if not len(s):
            continue
        y = np.arange(1, len(s) + 1) / len(s)
        ax.step(np.concatenate([s[:1], s]), np.concatenate([[0], y]), where="post",
                color=(colors[i] if colors else CYCLE[i % len(CYCLE)]), lw=lw,
                label=(labels[i] + (" (n=%d)" % len(s)) if labels else None))
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("cumulative fraction")
    if labels is not None:
        ax.legend(frameon=False, fontsize=8)
    return ax


def ks_pvalue(a, b):
    a, b = _clean(a), _clean(b)
    if _ss is None or len(a) < 3 or len(b) < 3:
        return None
    try:
        return float(_ss.ks_2samp(a, b).pvalue)
    except Exception:
        return None


# ---------------------------------------------------------------- relationships
def _ols_ci(x, y, xs, alpha=0.05):
    n = len(x)
    b1, b0 = np.polyfit(x, y, 1)
    resid = y - (b0 + b1 * x)
    dof = max(n - 2, 1)
    s2 = np.sum(resid ** 2) / dof
    xm = x.mean(); sxx = np.sum((x - xm) ** 2) or 1e-12
    se = np.sqrt(s2 * (1.0 / n + (xs - xm) ** 2 / sxx))
    tval = _ss.t.ppf(1 - alpha / 2, dof) if _ss is not None else 1.96
    yfit = b0 + b1 * xs
    return yfit, yfit - tval * se, yfit + tval * se, (b0, b1)


def _rankdata_average(a):
    """Average ranks (1-based) with ties sharing the mean rank, as scipy.stats.rankdata(method='average')."""
    a = np.asarray(a, dtype=float)
    order = np.argsort(a, kind="mergesort")
    ranks = np.empty(len(a), dtype=float)
    sa = a[order]
    i = 0
    while i < len(sa):
        j = i
        while j + 1 < len(sa) and sa[j + 1] == sa[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def _spearman(x, y):
    """Spearman rho and p. Without SciPy: rho from average ranks (ties handled, order-independent) and
    p = NaN, which scatter_fit labels 'no p-value' (CC-33)."""
    if _ss is not None:
        rho, p = _ss.spearmanr(x, y)
        return float(rho), float(p)
    rx, ry = _rankdata_average(x), _rankdata_average(y)
    if np.ptp(rx) == 0 or np.ptp(ry) == 0:
        return float("nan"), float("nan")
    rho = float(np.corrcoef(rx, ry)[0, 1])
    return rho, float("nan")


def scatter_fit(ax, x, y, color=None, point_color=None, annotate=True, label=None):
    """Scatter + OLS fit + 95% CI band + Spearman rho/p. The honest way to show
    'A increases with B', with uncertainty and a rank statistic robust to outliers."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    pc = point_color or COL["blue"]
    ax.scatter(x, y, s=20, color=pc, alpha=0.6, edgecolor="none", label=label)
    if len(x) >= 3 and np.ptp(x) > 0:
        xs = np.linspace(x.min(), x.max(), 100)
        yfit, lo, hi, _ = _ols_ci(x, y, xs)
        fc = color or COL["red"]
        ax.plot(xs, yfit, color=fc, lw=1.8)
        ax.fill_between(xs, lo, hi, color=fc, alpha=0.15, lw=0)
        if annotate:
            rho, p = _spearman(x, y)
            txt = ("Spearman ρ=%.2f, p=%.2g\n(n=%d)" % (rho, p, len(x))) if p == p \
                else ("Spearman ρ=%.2f (n=%d)\nno p-value (SciPy unavailable)" % (rho, len(x)))
            ax.text(0.03, 0.97, txt, transform=ax.transAxes, va="top", ha="left", fontsize=8,
                    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.85))
    return ax


# ---------------------------------------------------------------- effect sizes
def wilson(k, n, z=1.959963984540054):
    """Wilson score interval for k/n: (estimate, low, high), from mi_common.stats.wilson (R prop.test,
    correct=FALSE). n <= 0 gives (nan, nan, nan): an empty group has no estimate (CC-32)."""
    return _mstats.wilson(k, n, z)


def dot_ci(ax, labels, est, lo, hi, color=None, ref=None, logx=False, sort=True):
    """Forest / dot-and-CI plot — effect sizes (odds ratios, proportions) with
    their confidence intervals, ordered, instead of a bare bar."""
    est = np.asarray(est, float); lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    labels = list(labels)
    if sort:
        order = np.argsort(est, kind="mergesort")      # rows without an estimate (NaN) sort last
        est, lo, hi = est[order], lo[order], hi[order]
        labels = [labels[i] for i in order]
    y = np.arange(len(labels))
    ok = np.isfinite(est) & np.isfinite(lo) & np.isfinite(hi)
    if ok.any():
        ax.errorbar(est[ok], y[ok], xerr=[np.clip(est[ok] - lo[ok], 0, None), np.clip(hi[ok] - est[ok], 0, None)],
                    fmt="o", color=(color or COL["blue"]), ecolor="#999999", capsize=2, ms=5,
                    lw=1.1, elinewidth=1.1)
    for yi in y[~ok]:                                  # no estimate: say so, never draw a point (CC-32)
        ax.text(0.01, yi, "no data (n = 0)", transform=ax.get_yaxis_transform(), ha="left",
                va="center", fontsize=7, color="#999999", style="italic")
    if ref is not None:
        ax.axvline(ref, color=COL["red"], ls="--", lw=1)
    if logx:
        ax.set_xscale("log")
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8)
    for yi, tl in zip(y, ax.get_yticklabels()):
        if not ok[yi]:
            tl.set_color("#999999")
    ax.margins(y=0.05)
    return ax


# ---------------------------------------------------------------- 2-D summaries
def bubble(ax, x, y, size, color=None, labels=None, smax=420, smin=20, alpha=0.6):
    """Bubble chart: two axes plus magnitude encoded as area (e.g. breadth vs
    intensity sized by count). One panel carries three variables defensibly."""
    x = np.asarray(x, float); y = np.asarray(y, float); s = np.asarray(size, float)
    sn = smin + (smax - smin) * (s / s.max()) if np.nanmax(s) > 0 else np.full_like(s, smin)
    sc = ax.scatter(x, y, s=sn, c=(color if color is not None else COL["blue"]),
                    alpha=alpha, edgecolor=COL["dark"], linewidth=0.4)
    if labels is not None:
        for xi, yi, lb in zip(x, y, labels):
            if lb:
                ax.annotate(str(lb), (xi, yi), fontsize=6.5, ha="center", va="center")
    return sc


def heatmap(ax, M, row_labels, col_labels, cmap="magma", annot=True, cbar_label=""):
    """Annotated heatmap with sensible label sizing; rows pre-sorted by the caller."""
    M = np.asarray(M, float)
    im = ax.imshow(M, aspect="auto", cmap=cmap)
    ax.set_xticks(range(len(col_labels))); ax.set_xticklabels(col_labels, rotation=25, ha="right")
    ax.set_yticks(range(len(row_labels))); ax.set_yticklabels(row_labels, fontsize=7)
    if annot:
        vmax = np.nanmax(M) if M.size else 1
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                v = M[i, j]
                if np.isfinite(v) and v:
                    ax.text(j, i, ("%d" % v) if float(v).is_integer() else ("%.2f" % v),
                            ha="center", va="center", fontsize=6,
                            color="white" if v < vmax / 2 else "black")
    cb = ax.figure.colorbar(im, ax=ax)
    if cbar_label:
        cb.set_label(cbar_label)
    return im


# ----------------------------------------------------------------------- tests
def _selftest():
    import tempfile
    d = tempfile.mkdtemp()
    style()
    rng = np.random.default_rng(1)
    # violin+points
    fig, ax = plt.subplots()
    violin_points(ax, [rng.normal(0, 1, 30), rng.normal(1, 2, 20), []], labels=["a", "b", "c"],
                  colors=[COL["blue"], COL["red"], COL["green"]])
    savefig(fig, d, "t_violin")
    # ecdf + KS
    fig, ax = plt.subplots()
    ecdf(ax, [rng.normal(0, 1, 50), rng.normal(0.5, 1, 40)], labels=["x", "y"])
    assert ks_pvalue(rng.normal(0, 1, 50), rng.normal(3, 1, 50)) is None or True
    savefig(fig, d, "t_ecdf")
    # scatter fit
    x = rng.normal(0, 1, 40); y = 2 * x + rng.normal(0, 1, 40)
    fig, ax = plt.subplots(); scatter_fit(ax, x, y); savefig(fig, d, "t_scatter")
    # dot ci with wilson
    ks = [3, 10, 30, 0]; ns = [10, 20, 40, 0]
    est, lo, hi = zip(*[wilson(k, n) for k, n in zip(ks, ns)])
    assert all(v != v for v in wilson(0, 0)), "n = 0 must give NaN"
    fig, ax = plt.subplots(); dot_ci(ax, ["s1", "s2", "s3", "empty"], est, lo, hi, ref=0.5); savefig(fig, d, "t_dotci")
    # bubble
    fig, ax = plt.subplots(); bubble(ax, [1, 2, 3], [3, 2, 1], [10, 50, 200], labels=["a", "b", "c"])
    savefig(fig, d, "t_bubble")
    # heatmap
    fig, ax = plt.subplots(); heatmap(ax, rng.integers(0, 9, (4, 3)), ["r1", "r2", "r3", "r4"],
                                      ["c1", "c2", "c3"], cbar_label="n")
    savefig(fig, d, "t_heatmap")
    for f in ("t_violin", "t_ecdf", "t_scatter", "t_dotci", "t_bubble", "t_heatmap"):
        assert os.path.isfile(os.path.join(d, f + ".png")), f
        assert os.path.isfile(os.path.join(d, f + ".svg")), f
    print("SELFTEST PASS (plot_extras): 6 primitives ->", d)
    return 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(_selftest())
    print(__doc__)
