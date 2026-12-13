"""Reproduce the synthetic surface comparison, writing beside this script."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

from coherent import measurements, signals


ink, blue, red, muted = "#172d43", "#166598", "#b84720", "#496071"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "text.color": ink, "axes.labelcolor": ink, "axes.edgecolor": "#c0cfd7",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.color": muted, "ytick.color": muted})
fig, axes = plt.subplots(1, 3, figsize=(13.3, 5), gridspec_kw={"width_ratios": [1, 1.06, .9]})
fig.subplots_adjust(left=.06, right=.976, top=.70, bottom=.257, wspace=.34)
fig.text(.026, .896, "The same total reflected power can hide different angular patterns",
         fontsize=18, weight="bold")
fig.text(.026, .816, "Finite-duration scalar sources    /    Angular degrees 2–7    /    "
         "Synthetic surface measurements", fontsize=11, color=muted)
fig.text(.713, .816, r"$\tau_0 = 1.38026957\ldots$", color=blue, weight="bold", fontsize=12)
fig.text(.886, .816, r"$\tau_1 = \ln 4$", color=red, weight="bold", fontsize=12)
for ax, title in zip(axes, ["A   Same spectrum", "B   Different directions", "C   Weighted reading"]):
    ax.set_title(title, fontsize=12.5, pad=14, loc="left", weight="bold")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e1e8ec", lw=.7)
    ax.margins(x=0)
    ax.xaxis.set_major_locator(MaxNLocator(4))
q0 = .626
q = np.linspace(.535, .765, 440)
_, power, _, _ = measurements(q)
u, w, inc, out = signals([q0])
_, _, _, reading = measurements([q0])
D = 2.4**2+.49*u*u
omega = 2*.7*2.4/(6.25**2-.49*1.45)
H = np.sqrt(D*(1-omega**2*6.25*(1-u*u))-4.8*(1-.7*omega*(1-u*u))**2)
density = H*abs(out[:, 0])**2 / (abs(inc[:, 0])**2 @ w)[:, None]
a, b, c = axes
for i, color in enumerate((blue, red)):
    a.plot(q, power[i], lw=3.8 if i == 0 else 2.1, color=color,
           ls="-" if i == 0 else (0, (3, 3)))
    b.plot(u, density[i], lw=2.5, color=color)
    b.fill_between(u, density[i], color=color, alpha=.09)
a.axvline(q0, color=muted, lw=1, ls=":")
a.scatter(q0, .21390045, s=30, color=ink, zorder=3)
a.annotate("0.21390", (q0, .21390045), xytext=(-62, -22),
           textcoords="offset points", weight="bold")
a.set(xlabel=r"Detuning $q$  ($M^{-1}$)", ylabel="Reflected fraction", ylim=(0, .39))
b.set(xlabel=r"Position $u = \cos\theta$", ylabel="Power density per unit u", ylim=(0, .35))
b.set_xticks([-1, -.5, 0, .5, 1])
c.set(ylim=(.165, .190), xlim=(-.53, 1.53), ylabel="Weighted fraction", xlabel="Candidate clock")
c.set_xticks([0, 1], [r"$\tau_0$", r"$\tau_1$"])
c.axhspan(.17430, .17950, color="#e0eee9")
c.text(.5, .1769, "Certified gap", ha="center", va="center", color="#235a4f", weight="bold")
for i, color in enumerate((blue, red)):
    val = reading[i, 0]
    c.scatter(i, val, s=90, color=color, zorder=4)
    c.text(i, val+.0014, f"{val:.5f}", color=color, weight="bold", ha="center")
fig.text(.026, .082, "B–C   At q = 0.626 the two angular curves have equal area. Giving more weight "
         "to the equator separates the candidates.", color=ink, fontsize=11)
fig.text(.026, .027, "The shaded gap assumes the specified geometry, material and exact calibration. "
         "Angular access at the surface is hypothetical.", color=muted)
fig.savefig(Path(__file__).with_name("causal.png"), dpi=150)
