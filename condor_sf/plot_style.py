"""Compact matplotlib style for the SF study / slide figures.

scale_factor_2d.py applies `hep.style.ROOT` plus `axes.labelsize: x-large` and
`lines.linewidth = 5` at import time. Those settings are tuned for a single
full-page ROOT-style plot; on the multi-panel closure / scan figures they blow
the axis labels up until they overlap the tick labels and run off the canvas.

Any script that imports scale_factor_2d for its helpers but draws its own
figures should call `use_compact()` right after the import.
"""
from __future__ import annotations

import matplotlib as mpl

COMPACT = {
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 12,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 9,
    "legend.title_fontsize": 9,
    "figure.titlesize": 13,
    "lines.linewidth": 1.5,
    "lines.markersize": 5,
    "axes.linewidth": 0.9,
    "xtick.major.size": 4,
    "ytick.major.size": 4,
    "xtick.minor.size": 2,
    "ytick.minor.size": 2,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "errorbar.capsize": 0,
    "savefig.bbox": "tight",
}


_SCALABLE = ("font.size", "axes.labelsize", "axes.titlesize", "xtick.labelsize",
             "ytick.labelsize", "legend.fontsize", "legend.title_fontsize",
             "figure.titlesize", "lines.linewidth", "lines.markersize")


def use_compact(scale=1.0, **overrides):
    """Shrink fonts/line widths inherited from hep.style.ROOT to readable sizes.

    `scale` enlarges every text and marker size on the same canvas. A figure
    destined for a slide gets displayed at roughly a third of its native pixel
    width, so default-size labels end up a few pixels tall and unreadable when
    projected; scale~1.5 keeps them legible at that reduction.
    """
    params = dict(COMPACT)
    if scale != 1.0:
        for k in _SCALABLE:
            if k in params:
                params[k] = params[k] * scale
    mpl.rcParams.update(params)
    if overrides:
        mpl.rcParams.update(overrides)
