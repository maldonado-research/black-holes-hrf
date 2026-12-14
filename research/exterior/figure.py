"""Plot the two different measurement protocols from the note."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from research.boundary.response import clock, DEMO, TAU
from .experiment import read, separation, sky_power
from .kerr import exterior, FINE


def draw(path):
    ink, muted, paper = "#142D42", "#495E6B", "#FBFAF6"
    blue, red = "#006D77", "#AE4227"
    plt.rcParams.update({"font.size": 12, "text.color": ink, "axes.labelcolor": muted,
                         "xtick.color": ink, "ytick.color": ink, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.spines.left": False,
                         "axes.edgecolor": "#85959A", "axes.facecolor": paper})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(13, 5.8), facecolor=paper)
    fig.subplots_adjust(left=.105, right=.965, bottom=.19, top=.725, wspace=.32)
    fig.text(.035, .92, "Can a distant observer tell two surface clocks apart?",
             weight="bold", fontsize=21)
    fig.text(.035, .855, "Synthetic scalar waves in a Kerr exterior    /    "
             "Two measurement designs with different source assumptions",
             fontsize=13, color=muted)
    ax.set_title("A    Weighted power at one frequency", loc="left", pad=16,
                 weight="bold", fontsize=14)
    model = exterior(.626, FINE)
    u = np.linspace(0., 1., 2001)
    mask = 1-.620*u*u+.255*u**4
    for i, (tau, response, color) in enumerate(zip(TAU, model.pair(), (blue, red))):
        p = mask*DEMO.power(.626/(tau*clock(1-u*u)))
        low, high = sky_power(model, response)[-2:]
        for y, x1, x2 in [(3-i, p.min(), p.max()), (.65-i, low, high)]:
            ax.plot([100*x1, 100*x2], [y, y], lw=7, color=color,
                    solid_capstyle="round", zorder=3)
            label = f"{100*x1:.2f} – {100*x2:.2f}%"
            ax.text(50*(x1+x2), y+.24, label, ha="center", color=color,
                    weight="bold", fontsize=11)
    ax.set(ylim=(-.8, 4.2), xlim=(0, 23.8), xticks=np.arange(0, 21, 5),
           yticks=[3, 2, .65, -.35], yticklabels=["Clock 0", "Clock 1"]*2)
    ax.text(0, 3.87, "At the surface  ·  all patterns", weight="bold")
    ax.text(0, 1.43, "At infinity  ·  two modes", weight="bold")
    ax.set_xlabel("Fraction of incident power (%)", labelpad=9)
    ax.grid(axis="x", color="#DDE3E2")
    ax.tick_params(axis="y", length=0)
    bx.set_title("B    Complex waves from one direction", loc="left", pad=16,
                 weight="bold", fontsize=14)
    delay = np.linspace(-.95, 1.15, 501)
    for d, section, c, label in [(2, slice(1, 5), blue, "2 modes, 4 frequencies"),
                                 (3, slice(None), red, "3 modes, 6 frequencies")]:
        a, b = read()[section, :, :d].transpose(1, 0, 2)
        vals = 100*separation(a, b, .024*delay)
        bx.plot(delay, vals, lw=3, color=c, label=label)
        i = np.argmin(vals)
        bx.scatter(delay[i], vals[i], color=c, s=47, zorder=4)
        bx.text(delay[i], vals[i]+.083, f"{vals[i]:.4f}%", ha="center", weight="bold",
                fontsize=11, color=c)
    bx.axhline(0, lw=2, color=muted, ls=(0, (4, 3)), label="3 modes, 4 frequencies")
    bx.set(xlim=(delay[0], delay[-1]), ylim=(-.045, 1.34), xticks=[-.8, -.4, 0, .4, .8], yticks=np.arange(0, 1.05, .2))
    bx.legend(loc="upper center", frameon=True, edgecolor="none", framealpha=1, fontsize=10.5, ncols=1)
    bx.grid(axis="y", color="#DDE3E2")
    bx.tick_params(axis="y", length=0)
    bx.set_xlabel("Relative arrival time (mass units)", labelpad=9)
    bx.set_ylabel("Smallest relative mismatch (%)", labelpad=8)
    fig.text(.035, .035, "A   Same angular weight, different locations.    "
             "B   Zoom near the smallest gaps. The proof checks all arrival times.",
             color=muted, fontsize=11)
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    draw(parser.parse_args().path)
