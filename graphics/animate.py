"""Draw figures/tracking.gif and figures/residuals.gif from results/. Run main.m first. Needs ffmpeg."""

import math
import sys
from pathlib import Path

import numpy as np
from stage import *

ROOT = Path(__file__).resolve().parent.parent
FIGURES = ROOT / "figures"
R = 2440.0                      # radius of Mercury, km
SUN_LINE = 18.0                 # direction from the Sun to Mercury, deg
EARTH = np.degrees(np.arctan2(-18948072.96, 91261509.43))      # direction of the ground station


def table(name):
    return np.genfromtxt(ROOT / "results" / name, delimiter=",", names=True)


def unit(deg):
    return np.array([math.cos(math.radians(deg)), math.sin(math.radians(deg))])


def tracking(stills=None):
    """The orbit, the line of sight to Earth and the observations as they come in."""
    W, H = 880, 480
    orbit = table("orbit.csv")
    obs = np.loadtxt(ROOT / "data" / "observables.txt", encoding="utf-8-sig")
    hours = obs[:, 0] / 3600
    dist = (obs[:, 1] - obs[:, 1].mean()) / 1000               # thousand km
    centre, scale = np.array([252.0, 262.0]), 0.0465
    px = lambda p: centre + scale * np.asarray(p) * [1, -1]
    scene = (0, 0, 520, H)

    rate = Chart((590, 92, 268, 136), (0, 4.5), (-3, 3))
    rng = Chart((590, 292, 268, 136), (0, 4.5), (-4, 4))
    ticks = [(h, str(h)) for h in range(5)]

    g = Canvas(W, H)
    g.clip(*scene)

    def strip(direction, colour, alpha):
        u, n = unit(direction), unit(direction + 90)
        q = [px(R * n), px(R * n + 16000 * u), px(-R * n + 16000 * u), px(-R * n)]
        g.polygon(q, colour, alpha)
        for s in (1, -1):
            g.line([px(s * R * n), px(s * R * n + 16000 * u)], colour if colour != "#000000" else SOFT, 1, 0.35)

    strip(SUN_LINE, "#000000", 0.45)
    strip(EARTH + 180, BLUE, 0.13)
    path = np.column_stack([orbit["x_km"], orbit["y_km"]])
    g.line([px(p) for p in path[: 8580 // 30 + 1]], AXIS, 1.2)
    g.image(mercury(round(R * scale), SUN_LINE + 180), *(centre - round(R * scale) - 1))
    for k in range(3):                                         # sunlight
        a = np.array([22.0, 410 + 22 * k])
        g.arrow(*a, *(a + 64 * unit(SUN_LINE) * [1, -1]), SUN, 2, 8)
    g.unclip()
    g.text(96, 449, "sunlight", 13, SOFT)
    g.text(488, 98, "shadow", 13, SOFT, 0.5)
    g.text(54, 200, "hidden", 13, SOFT, 0.5)
    g.text(54, 216, "from Earth", 13, SOFT, 0.5)
    g.text(22, 34, "Tracking a Mercury orbiter from Earth", 17, INK, bold=True)
    gap = (7650 / 3600, 9570 / 3600)
    for ch, lab, tk in ((rate, "Range-rate [km/s]", (-2, 0, 2)), (rng, "Range minus mean [1000 km]", (-3, 0, 3))):
        for a, b in ((0, 1005 / 3600), gap):
            x0, x1 = ch.x(a), ch.x(b)
            g.rect(x0, ch.box[1], x1 - x0, ch.box[3], BLUE, 0.13)
        ch.axes(g, ticks, [(v, f"{v:+d}" if v else "0") for v in tk], lab)
    g.text(float(rate.x(sum(gap) / 2)), rate.box[1] - 5, "hidden", 11, SOFT, 0.5)
    g.text(rng.box[0] + rng.box[2], H - 14, "time [h]", 12, SOFT, 1)
    base = g

    e = unit(EARTH)
    times = np.arange(0, 16201, 60)
    chosen = times if stills is None else np.asarray(stills)
    for t in chosen:
        g = Canvas(W, H, base)
        i = int(t // 30)
        p, hidden = path[i], bool(orbit["hidden_from_earth"][i])
        s = px(p)
        for k in range(26):                                    # fading trail
            j = i - 2 * k
            if j < 2:
                break
            g.line([px(path[j]), px(path[j - 2])], mix(BLUE, BACK, k / 26), 3)
        if not hidden:
            far = (scene[2] - s[0]) / e[0]
            g.line([s, s + far * e * [1, -1]], BLUE, 1.6, 0.9, dash=[9, 7], offset=-(t / 60 * 6) % 16)
        v = path[min(i + 1, len(path) - 1)] - path[max(i - 1, 0)]
        spacecraft(g, *s, math.degrees(math.atan2(v[1], v[0])), SUN_LINE + 90, 0.85, wings=2,
                   colour="#7c879c" if hidden else "#dfe5ee")
        g.text(22, 56, f"t = {t // 3600} h {t % 3600 // 60:02d} min", 13, SOFT)
        g.text(498, 356, "to Earth,", 13, SOFT, 1)
        g.text(498, 373, "93 million km", 13, SOFT, 1)
        if hidden:
            g.text(22, 76, "behind Mercury: no signal", 13, INK)
        k = obs[:, 0] <= t
        for ch, y, col in ((rate, obs[:, 2], BLUE), (rng, dist, ORANGE)):
            q = ch.points(hours[k], y[k])
            for a, b in q:
                g.dot(a, b, 1.9, col)
            if len(q) and not hidden and t - obs[k, 0][-1] < 60:
                g.dot(*q[-1], 4, col, ring=BACK)
        yield g.frame()


def nice(limit):
    """A 1-2-5 step that puts two or three grid lines on each side of zero."""
    raw = limit / 2.4
    ten = 10 ** math.floor(math.log10(raw))
    return next(m * ten for m in (1, 2, 5, 10) if m * ten >= raw * 0.999)


def label(value, step, units):
    """Value in the unit that suits the step. units: (size in base units, name), largest first."""
    size, name = next((u for u in units if step >= u[0] * 0.999), units[-1])
    digits = max(0, -math.floor(math.log10(step / size) + 1e-9))
    return "0" if value == 0 else f"{value / size:+.{digits}f} {name}"


def residuals(stills=None):
    """Observed minus computed, before and after each correction, on an axis that zooms with it."""
    W, H = 880, 440
    r = table("residuals.csv")
    n = (len(r.dtype.names) - 1) // 2
    data = [np.array([r[f"range_km_{k}"] * 1e3 for k in range(n)]), np.array([r[f"rate_kms_{k}"] * 1e3 for k in range(n)])]
    limit = [np.array([1.25 * np.abs(d).max(1)]).ravel() for d in data]
    units = [((1000, "km"), (1, "m"), (0.01, "cm")), ((1, "m/s"), (0.001, "mm/s"))]
    boxes = [(112, 92, 744, 124), (112, 266, 744, 124)]
    words = ["Fitting the orbit: a priori values", "Fitting the orbit: after the first correction",
             "Fitting the orbit: after the second correction"]
    size = [["5.6 km", "9.6 m", "11 cm"], ["2.9 m/s", "5.3 mm/s", "0.02 mm/s"]]
    hours = r["t_s"] / 3600
    smooth = lambda s: s * s * (3 - 2 * s)

    plan = [(0, 0.0, 0.0)] * 26                                # (iteration, share of the correction, share of the zoom)
    for k in range(n - 1):
        plan += [(k, smooth(s), 0.0) for s in np.linspace(0, 1, 22)] + [(k, 1.0, 0.0)] * 5
        plan += [(k, 1.0, smooth(s)) for s in np.linspace(0, 1, 34)] + [(k + 1, 0.0, 0.0)] * 24
    if stills is not None:
        plan = [plan[i] for i in stills]

    base = Canvas(W, H)
    base.text(boxes[0][0] + boxes[0][2], 34, "the axes zoom in as the misfit shrinks", 13, SOFT, 1)
    for k, s, zoom in plan:
        g = Canvas(W, H, base)
        done = zoom > 0.6
        now = k + 1 if done or s >= 0.5 else k
        g.text(22, 34, words[now], 17, INK, bold=True)
        for d, lim, box, unit_, name, col, tag in zip(data, limit, boxes, units, ("Range", "Range-rate"), (BLUE, ORANGE), size):
            top = lim[k] ** (1 - zoom) * lim[min(k + 1, n - 1)] ** zoom
            y = (1 - s) * d[k] + s * d[min(k + 1, n - 1)]
            ch = Chart(box, (0.2, 4.6), (-top, top))
            step = nice(top)
            marks = [m * step for m in range(-2, 3) if abs(m * step) <= top]
            ch.axes(g, [(h, str(h)) for h in range(1, 5)] if name != "Range" else [], [(v, label(v, step, unit_)) for v in marks],
                    f"{name}: observed minus computed, {tag[now]} rms")
            g.clip(box[0] - 4, box[1] - 1, box[2] + 8, box[3] + 2)
            for a, b in ch.points(hours, y):
                g.dot(a, b, 2.4, col)
            g.unclip()
        g.text(boxes[1][0] + boxes[1][2], H - 12, "time [h]", 12, SOFT, 1)
        yield g.frame()


if __name__ == "__main__":
    FIGURES.mkdir(exist_ok=True)
    chosen = sys.argv[1:] or ["tracking", "residuals"]
    if "tracking" in chosen:
        write_gif(FIGURES / "tracking.gif", tracking(), (880, 480), hold=2.5)
    if "residuals" in chosen:
        write_gif(FIGURES / "residuals.gif", residuals(), (880, 440), hold=2.5, colours=64)
