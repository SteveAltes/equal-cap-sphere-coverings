#!/usr/bin/env python3
"""Draw the two local cap patterns from the archived and proposed directions.

Research direction: Steve Altes and Remy Altes.
Mathematics, programming and figure: Perplexity Computer.
This illustration is numerical. See check_sky.py for rigorous inequalities.
"""
from pathlib import Path
import argparse
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle

import compare as B
import icosa as I
import unpack

ARC = np.deg2rad(1 / 3600)               # radians per arcsecond
RADIUS = np.deg2rad(1.4497)
LIMIT = 1.2
HEIGHT = 0.82
INK = "#15364A"
COLORS = ["#F5A542", "#E4EFF2", "#83BBC7", "#086370"]


def unit(v):
    v = np.asarray(v, dtype=float)
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def reference():
    filename = "icov3-7682-16-16.txt"
    seeds = []
    for row in (B.OLD / filename).read_text().splitlines():
        if row in B.SPECIAL:
            seeds.append(B.SPECIAL[row])
        else:
            seeds.append([a for a, _ in B.raw_seed(row)])
    points, _ = I.rays(seeds, 7682)
    records = json.loads((I.HERE / "old_holes.json").read_bytes())
    return unit(points), unit(records[filename]["ray"])


def proposed():
    design = json.loads((I.ROOT / "7652.json").read_bytes())
    points = unit(I.rays(design["seeds"], 7652)[0])
    # Choose a nearly extremal outward face normal using the stored triangles.
    a, b, c = points[np.asarray(design["face_orbits"])].transpose(1, 0, 2)
    normals = unit(np.cross(b - a, c - a))
    offsets = np.sum(normals * a, axis=1)
    k = np.argmin(np.abs(offsets))
    return points, normals[k] * np.sign(offsets[k])


def panel(ax, points, center, expected):
    # Center a gnomonic chart on this direction. Rotate each chart so one
    # of its three closest fields lies above the center. No rescaling.
    distances = np.arctan2(np.linalg.norm(np.cross(points, center), axis=1),
                           points @ center)
    ids = np.argsort(distances)
    diff = (distances[ids] - RADIUS) / ARC
    if not (diff[3] > np.hypot(LIMIT, HEIGHT)
            and np.ptp(diff[:3]) < 0.00001
            and (0.26 < diff[0] < 0.28 if expected == 0 else -0.27 < diff[0] < -0.26)):
        raise ValueError("The local chart does not isolate the expected three fields.")
    print(len(points), "nearest three minus radius (arcsec):", diff[:3],
          "next:", round(float(diff[3]), 3))
    closest = points[np.sort(ids[:3])]
    up = unit(closest[0] - (closest[0] @ center) * center)
    right = unit(np.cross(up, center))
    x = np.linspace(-LIMIT, LIMIT, 1441)
    y = np.linspace(-HEIGHT, HEIGHT, 985)
    u, v = x[None, :] * ARC, y[:, None] * ARC
    # A chart point corresponds to the normalized ray center + u*right + v*up.
    cutoff = np.cos(RADIUS) * np.sqrt(1 + u*u + v*v)
    scores = [(q @ center) + u * (q @ right) + v * (q @ up) - cutoff
              for q in closest]
    multiplicity = sum((s >= 0).astype(np.int8) for s in scores)
    if multiplicity[len(y)//2, len(x)//2] != expected:
        raise ValueError("Unexpected number of fields at chart center.")
    ax.imshow(multiplicity, origin="lower", cmap=ListedColormap(COLORS),
              extent=(-LIMIT, LIMIT, -HEIGHT, HEIGHT), vmin=-0.5, vmax=3.5,
              interpolation="nearest", aspect="equal")
    for score in scores:
        ax.contour(x, y, score, levels=[0], colors=[INK], linewidths=1.1)
    ax.text(0, 0, str(expected), color=INK if expected == 0 else "white",
            fontsize=22, weight="bold", va="center", ha="center")
    ax.set(xlim=(-LIMIT, LIMIT), ylim=(-HEIGHT, HEIGHT))
    ax.set_axis_off()


def draw(out):
    unpack.prepare()
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK})
    fig = plt.figure(figsize=(12, 5.7), facecolor="white", dpi=180)
    for left, samples, title, count in (
        (0.03, reference(), "Archived layout  ·  7,682 pointings", 0),
        (0.515, proposed(), "New layout  ·  7,652 pointings", 3),
    ):
        ax = fig.add_axes((left, 0.171, 0.455, 0.675))
        panel(ax, *samples, count)
        fig.text(left, 0.89, title, fontsize=16, weight="bold", va="baseline")
    for x, color, label in zip((0.03, 0.246, 0.407, 0.582), COLORS,
                               ("0  Uncovered", "1 field", "2 fields", "3 fields")):
        fig.add_artist(Rectangle((x, 0.073), 0.018, 0.038,
                                 transform=fig.transFigure,
                                 facecolor=color, edgecolor="#8A9EAC", linewidth=0.45))
        fig.text(x + 0.027, 0.092, label, va="center", fontsize=13)
    length = 0.5 * 0.455 / (2 * LIMIT)
    mid = 0.88
    fig.add_artist(plt.Line2D([mid - length/2, mid + length/2], [0.119]*2,
                              transform=fig.transFigure, color=INK,
                              lw=2.0, solid_capstyle="butt"))
    fig.text(mid, 0.052, "0.5 arcsecond", ha="center", fontsize=12)
    fig.savefig(out, dpi=180, metadata={"Title": "Equal caps of radius 1.4497 degrees"})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("sky-detail.png"))
    draw(p.parse_args().out)
