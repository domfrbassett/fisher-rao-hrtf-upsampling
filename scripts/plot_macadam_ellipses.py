"""MacAdam (1942) colour-matching ellipses of observer PGN on the CIE 1931 (x, y) chromaticity diagram.

Inputs
  scripts/data/macadam1942_pgn.csv          centre, semi-axes a and b (units of 1e-3 in x, y) and angle of the
                                            major axis from the x axis (deg, anticlockwise) of the 25 ellipses,
                                            as tabulated by Wyszecki and Fielder (1971), Table III, and by
                                            Wyszecki and Stiles (2000), Table 2(5.4.1)
  scripts/data/cie1931_spectral_locus.csv   CIE 1931 2-degree spectral locus, 380 to 700 nm in 1-nm steps
Output
  paper/figures/macadam1942_ellipses.pdf    ellipses drawn at ten times their size, as in MacAdam (1942)
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "scripts" / "data"
OUT = ROOT / "paper" / "figures" / "macadam1942_ellipses.pdf"
COLOUR = (0.12, 0.37, 0.72)
MAGNIFICATION = 10
LABELLED_NM = (460, 480, 490, 500, 510, 520, 540, 560, 580, 600, 620)


def main() -> None:
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
                         "mathtext.fontset": "cm", "font.size": 9, "pdf.fonttype": 42})
    ell = np.genfromtxt(DATA / "macadam1942_pgn.csv", delimiter=",", names=True)
    loc = np.genfromtxt(DATA / "cie1931_spectral_locus.csv", delimiter=",", names=True)

    fig, ax = plt.subplots(figsize=(3.6, 3.75))
    x, y = loc["x"], loc["y"]
    ax.plot(np.r_[x, x[0]], np.r_[y, y[0]], color="black", linewidth=0.7)
    centre = np.array([1 / 3, 1 / 3])
    for wl in LABELLED_NM:
        i = int(np.flatnonzero(loc["wavelength_nm"] == wl)[0])
        p = np.array([x[i], y[i]])
        d = (p - centre) / np.linalg.norm(p - centre)
        ax.plot(*np.c_[p, p + 0.012 * d], color="black", linewidth=0.6)
        ax.text(*(p + 0.04 * d), f"{wl}", fontsize=6.5, ha="center", va="center")

    t = np.linspace(0, 2 * np.pi, 200)
    for r in ell:
        th = np.radians(r["theta_deg"])
        a, b = MAGNIFICATION * r["a_1e3"] * 1e-3, MAGNIFICATION * r["b_1e3"] * 1e-3
        ex = r["x0"] + a * np.cos(t) * np.cos(th) - b * np.sin(t) * np.sin(th)
        ey = r["y0"] + a * np.cos(t) * np.sin(th) + b * np.sin(t) * np.cos(th)
        ax.plot(ex, ey, color=COLOUR, linewidth=0.9)
        ax.plot(r["x0"], r["y0"], ".", color=COLOUR, markersize=1.5)

    ax.set_xlim(-0.1, 0.8)
    ax.set_ylim(-0.07, 0.9)
    ax.spines["bottom"].set_bounds(0, 0.8)
    ax.spines["left"].set_bounds(0, 0.8)
    ax.set_aspect("equal")
    ax.set_xticks(np.arange(0, 0.81, 0.2))
    ax.set_yticks(np.arange(0, 0.91, 0.2))
    ax.set_xlabel("$x$")
    ax.set_ylabel("$y$")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print(f"Wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
