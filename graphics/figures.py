"""Draw figures/altitude.png from results/. Run main.m first."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BLUE, ORANGE, GREY = "#0B5FA5", "#C4520A", "#6B6B6B"
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
    "legend.frameon": False, "savefig.dpi": 220,
})


def spans(ax, hours, flag, colour, alpha):
    """Shade the times when flag is set."""
    edge = np.flatnonzero(np.diff(np.r_[0, flag, 0]))
    for a, b in edge.reshape(-1, 2):
        ax.axvspan(hours[a], hours[min(b, len(hours) - 1)], color=colour, alpha=alpha, lw=0)


def altitude():
    o = np.genfromtxt(ROOT / "results" / "orbit.csv", delimiter=",", names=True)
    h = o["t_s"] / 3600
    fig, ax = plt.subplots(3, 1, figsize=(7.2, 5.6), sharex=True, layout="constrained")

    ax[0].plot(h, o["altitude_km"], color=BLUE, lw=1.6)
    spans(ax[0], h, o["hidden_from_earth"], BLUE, 0.10)
    ax[0].set(title="Altitude above Mercury (shaded: hidden from Earth, no tracking)", ylabel="altitude [km]", ylim=(300, 1700))

    ax[1].plot(h, 1e5 * o["sigma_altitude_km"], color=BLUE, lw=1.6)
    ax[1].set(title="Uncertainty of the altitude", ylabel="1 sigma [cm]", ylim=(0, 3.5))

    spans(ax[2], h, o["in_shadow"], "k", 0.10)
    ax[2].axhline(0, color=GREY, lw=0.8)
    ax[2].plot(h, 1e3 * o["eclipse_change_km"], color=ORANGE, lw=1.6)
    ax[2].set(title="Altitude change if sunlight stops in Mercury's shadow (shaded: in the shadow)", ylabel="change [m]",
              xlabel="time [h]", ylim=(-1.05, 1.05), xlim=(0, 4.55))
    for a in ax:
        a.grid(axis="y", color="#E4E4E4", lw=0.7)
        a.set_axisbelow(True)
    return fig


if __name__ == "__main__":
    (ROOT / "figures").mkdir(exist_ok=True)
    altitude().savefig(ROOT / "figures" / "altitude.png")
