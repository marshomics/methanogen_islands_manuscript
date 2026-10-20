"""Layout defects of a matplotlib figure, measured on the rendered text (follow-up gate leaf-F3:P1).

layout_issues(fig) draws the figure (so the layout engine has run) and returns a list of problems:
  - the figure title (suptitle) overlaps, or comes within CLEARANCE_PT of, a panel title, an axis label, a tick label,
    a legend or the plotting area of any axes;
  - a text artist (figure title, panel title, axis label, tick label) or a legend lies partly outside the figure,
    unless the figure is saved with a tight bounding box (bbox_inches='tight' or savefig.bbox 'tight'), which
    enlarges the saved image to every artist.
Extents are the renderer's window extents in display pixels at the figure's dpi; a text artist counts only when it
is visible and has non-blank text, a tick label only when the axis draws its tick (ticks outside the view limits
have labels that are never drawn). Used by tools/figprobe.py (MI_FIGPROBE_LAYOUT=1) and the figure tests.
"""
from matplotlib.transforms import Bbox

CLEARANCE_PT = 1.0   # the figure title must keep at least this distance (points) from everything it could hit
OUTSIDE_TOL_PX = 1.0


def _visible_text(t):
    return t is not None and t.get_visible() and bool(t.get_text().strip())


def drawn_tick_labels(axis):
    """Tick labels the axis draws: its ticks inside the view limits (Axis._update_ticks, as Axis.draw uses)."""
    if hasattr(axis, "_update_ticks"):
        ticks = axis._update_ticks()
    else:  # fallback for a matplotlib without the private helper: filter by the view interval
        lo, hi = sorted(axis.get_view_interval())
        eps = 1e-10 * (hi - lo or 1)
        ticks = [t for t in axis.get_major_ticks() + axis.get_minor_ticks() if lo - eps <= t.get_loc() <= hi + eps]
    return [lab for t in ticks for lab in (t.label1, t.label2) if lab.get_visible()]


def elements(fig, renderer):
    """[(kind, owner, Bbox)] of every element the layout check looks at."""
    out = []
    st = getattr(fig, "_suptitle", None)
    if _visible_text(st):
        out.append(("figure title", "figure", st.get_window_extent(renderer)))
    for i, ax in enumerate(fig.axes):
        if not ax.get_visible():
            continue
        owner = f"axes {i}" + (f" ('{ax.get_title()[:40]}')" if ax.get_title() else "")
        for t in (ax.title, getattr(ax, "_left_title", None), getattr(ax, "_right_title", None)):
            if _visible_text(t):
                out.append(("panel title", owner, t.get_window_extent(renderer)))
        for t, kind in ((ax.xaxis.label, "x label"), (ax.yaxis.label, "y label")):
            if _visible_text(t):
                out.append((kind, owner, t.get_window_extent(renderer)))
        for t in drawn_tick_labels(ax.xaxis) + drawn_tick_labels(ax.yaxis):
            if _visible_text(t):
                out.append(("tick label", owner, t.get_window_extent(renderer)))
        leg = ax.get_legend()
        if leg is not None and leg.get_visible():
            out.append(("legend", owner, leg.get_window_extent(renderer)))
        out.append(("plotting area", owner, ax.get_window_extent(renderer)))
    return out


def _intersects(a, b):
    return min(a.x1, b.x1) - max(a.x0, b.x0) > 0 and min(a.y1, b.y1) - max(a.y0, b.y0) > 0


def layout_issues(fig, tight=False):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    w, h = fig.bbox.width, fig.bbox.height
    pad = CLEARANCE_PT * fig.dpi / 72.0
    els = elements(fig, renderer)
    issues = []
    for kind, owner, b in els:
        if kind != "figure title":
            continue
        grown = Bbox.from_extents(b.x0 - pad, b.y0 - pad, b.x1 + pad, b.y1 + pad)
        for k2, o2, b2 in els:
            if k2 != "figure title" and _intersects(grown, b2):
                issues.append(f"figure title within {CLEARANCE_PT:g} pt of the {k2} of {o2}")
    for kind, owner, b in els:
        if tight or kind == "plotting area":
            continue
        if b.x0 < -OUTSIDE_TOL_PX or b.y0 < -OUTSIDE_TOL_PX or b.x1 > w + OUTSIDE_TOL_PX or b.y1 > h + OUTSIDE_TOL_PX:
            issues.append(f"{kind} of {owner} extends outside the figure")
    return sorted(set(issues))
