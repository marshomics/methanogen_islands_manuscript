#!/usr/bin/env python3
"""Run a pipeline script and record what each saved figure shows (for the signature detectors).

    python tools/figprobe.py OUT.json SCRIPT.py [script arguments ...]

Installs a hook on matplotlib.figure.Figure.savefig, runs SCRIPT.py as __main__ with the given arguments, and
writes OUT.json: one entry per saved figure, keyed by the final file stem (atomic writes through
os.replace/os.rename/shutil.move are followed; the first save of each stem is kept) with the suptitle and, per axes, the
title, x/y labels, tick labels with their positions, legend texts and handle colours, bars (x, y, width, height, facecolor as
#rrggbb) and the number of points in each scatter collection. The script's exit status is passed through; the
JSON is written even when the script fails.
With MI_FIGPROBE_LAYOUT=1 every record also has 'layout_issues' (tools/figure_layout.py: the figure title too close
to or over another element, text outside the figure), measured on the drawn figure just before it is saved.
"""
import json
import os
import runpy
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import colors as mcolors  # noqa: E402
from matplotlib.collections import PathCollection  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

LAYOUT = os.environ.get("MI_FIGPROBE_LAYOUT") == "1"
if LAYOUT:  # this file's directory explicitly: with PYTHONSAFEPATH set Python does not put it on sys.path
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from figure_layout import layout_issues  # noqa: E402
    sys.path.pop(0)

RECORD = {}
BY_PATH = {}   # absolute path written by savefig (or the path it was renamed to) -> record


def _handle_color(h):
    for get in ("get_facecolor", "get_markerfacecolor", "get_color"):
        f = getattr(h, get, None)
        if f is None:
            continue
        try:
            c = f()
            if hasattr(c, "__len__") and len(c) and not isinstance(c, str) and hasattr(c[0], "__len__"):
                c = c[0]
            return mcolors.to_hex(c, keep_alpha=False)
        except (ValueError, TypeError, IndexError):
            continue
    return ""


def _axes(ax):
    leg = ax.get_legend()
    handles = (getattr(leg, "legend_handles", None) or getattr(leg, "legendHandles", None) or []) if leg else []
    bars = []
    for p in ax.patches:
        if isinstance(p, Rectangle) and p.get_width() is not None:
            bars.append({"x": float(p.get_x()), "y": float(p.get_y()), "w": float(p.get_width()),
                         "h": float(p.get_height()), "color": mcolors.to_hex(p.get_facecolor(), keep_alpha=False)})
    return {"title": ax.get_title(), "xlabel": ax.get_xlabel(), "ylabel": ax.get_ylabel(),
            "yticks": [float(t) for t in ax.get_yticks()], "yticklabels": [t.get_text() for t in ax.get_yticklabels()],
            "xticks": [float(t) for t in ax.get_xticks()], "xticklabels": [t.get_text() for t in ax.get_xticklabels()],
            "legend": [t.get_text() for t in leg.get_texts()] if leg else [],
            "legend_title": leg.get_title().get_text() if leg else "",
            "legend_colors": [_handle_color(h) for h in handles],
            "bars": bars,
            "scatter_points": [len(c.get_offsets()) for c in ax.collections if isinstance(c, PathCollection)]}


def _abspath(fname):
    if isinstance(fname, (str, os.PathLike)):
        return os.path.abspath(os.fspath(fname))
    name = getattr(fname, "name", None)  # an open file object
    return os.path.abspath(name) if isinstance(name, str) else None


def _hook(orig):
    def savefig(self, fname, *a, **k):
        path = _abspath(fname)
        if path is not None:
            try:
                BY_PATH[path] = {"suptitle": self._suptitle.get_text() if self._suptitle else "",
                                 "axes": [_axes(ax) for ax in self.axes]}
            except Exception as e:  # recording must never change the script's behaviour
                BY_PATH[path] = {"error": f"{type(e).__name__}: {e}"}
            if LAYOUT:
                try:
                    bb = k.get("bbox_inches", matplotlib.rcParams["savefig.bbox"])
                    BY_PATH[path]["layout_issues"] = layout_issues(self, tight=(bb == "tight"))
                except Exception as e:
                    BY_PATH[path]["layout_issues"] = [f"layout check failed: {type(e).__name__}: {e}"]
        return orig(self, fname, *a, **k)
    return savefig


def _follow(orig):
    """Atomic writes (mkstemp + os.replace): move the record to the name the file ends up with."""
    def moved(src, dst, *a, **k):
        r = orig(src, dst, *a, **k)
        try:
            ps, pd_ = _abspath(src), _abspath(dst)
            if ps in BY_PATH and pd_ is not None:
                if os.path.isdir(pd_):
                    pd_ = os.path.join(pd_, os.path.basename(ps))
                BY_PATH[pd_] = BY_PATH.pop(ps)
        except Exception:
            pass
        return r
    return moved


def _finalise():
    for path, rec in BY_PATH.items():
        stem = os.path.splitext(os.path.basename(path))[0]
        if stem.startswith(".tmp"):
            continue  # a temporary file that was never renamed is not an output
        RECORD.setdefault(stem, rec)


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    out, script, args = sys.argv[1], sys.argv[2], sys.argv[3:]
    Figure.savefig = _hook(Figure.savefig)
    import shutil
    os.replace, os.rename, shutil.move = _follow(os.replace), _follow(os.rename), _follow(shutil.move)
    sys.argv = [script] + args
    sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
    rc = 0
    try:
        runpy.run_path(script, run_name="__main__")
    except SystemExit as e:
        rc = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
    finally:
        _finalise()
        with open(out, "w") as fh:
            json.dump(RECORD, fh, indent=1)
    sys.exit(rc)


if __name__ == "__main__":
    main()
