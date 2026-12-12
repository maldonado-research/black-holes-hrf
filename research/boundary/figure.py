"""Rebuild the synthetic comparison figure with the pinned v72 dependencies."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

from match import match
from modes import PROBE, ranges, separation

INK, RED, BLUE, TEAL = "#152f46", "#ad4827", "#225da6", "#04796d"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b7c5d2", "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
fig, axes = plt.subplots(1, 3, figsize=(13, 4.55))
fig.subplots_adjust(left=.069, bottom=.245, top=.72, right=.98, wspace=.35)
fig.text(.02, .904, "When different surface responses give the same reflected power",
         size=18, weight="bold")
fig.text(.02, .826, "Scalar model on a rotating surface   /   Synthetic example   /   "
         "All reflected directions collected", color="#496375", size=11)
for ax in axes:
    ax.grid(axis="y", color="#e5ebef")
    ax.set_axisbelow(True)
    ax.set_xlabel(r"Angular frequency  $q=|\omega-m\Omega|$  ($M^{-1}$)", labelpad=7)
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.margins(x=0)

q = np.linspace(.65225, .65295, 301)
for ax, ell in zip(axes[:2], (3, 4)):
    gap = separation(ranges(q, ell))
    ax.fill_between(q, 0., gap, where=gap < 0, color="#cde9e5")
    ax.fill_between(q, 0., gap, where=gap > 0, color="#f5d9c7")
    ax.plot(q, gap, lw=2, color=INK)
    ax.axhline(0., color="#658193", lw=.85)
    ax.plot(PROBE, separation(ranges([PROBE], ell))[0], 'o', color=RED if ell==3 else TEAL)
    ax.set_title("A   Two modes  (ℓ = 2, 3)" if ell==3 else "B   Three modes  (ℓ = 2, 3, 4)",
                 loc="left", size=12, weight="bold", pad=12)
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)
    ax.yaxis.get_offset_text().set_position((-.16, 0))
    ax.text(.5, .32 if ell == 3 else .48, "Small positive gap" if ell==3 else "Power ranges overlap",
            transform=ax.transAxes, color=RED if ell==3 else TEAL, ha="center", weight="bold",
            bbox=dict(facecolor="white", edgecolor="none", alpha=.85))
axes[0].set_ylabel("Signed power gap")
q = np.linspace(.54, .78, 501)
_, powers = match(q)
ax = axes[2]
ax.plot(q, powers[:, 0], lw=4, color=BLUE, label=r"$\tau = 1.38026957\ldots$")
ax.plot(q, powers[:, 1], lw=1.8, color="#ffcc7a", ls=(0, (4, 3)), label=r"$\tau = \ln 4$")
ax.set_title("C   Matched power curves", loc="left", size=12, weight="bold", pad=12)
ax.set_ylabel("Reflected fraction")
ax.legend(loc="upper center", frameon=False, fontsize=9, handlelength=3)
fig.text(.02, .036, "A–B   Negative values mean overlap. Vertical scales differ.    "
         "C   Each candidate uses a different, smoothly varying mix of the same three modes.",
         size=10, color="#496375")
fig.savefig(Path(__file__).with_name("comparison.png"), dpi=155)
