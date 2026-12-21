"""Render the ellipse figures.

Every panel uses the same directions, tangent basis, orthographic projection and canvas, so panels differ only in
the covariances drawn.

Inputs
  results/evaluation/analysis/median_reference_tensors.npz
  results/evaluation/analysis/matched_observer.npz   per-subject reference Fisher tensors at the plotted directions
  results/audits/barumerli_response_covariance_16k.mat
  matlab/postprocessing/plotted_directions.csv
Outputs
  paper/figures/median_crb_ellipses.png                     four views of the 95% CRB ellipses (README)
  paper/figures/median_barumerli_map_response_covariance.png  four views of the observer's response covariance
  paper/figures/ellipse_comparison.png                      front and left views of the Cramer-Rao bound (black;
                                                            median over subjects of the inverse Fisher tensor)
                                                            over the localisation observer's response covariance
                                                            (blue; median over subjects), both one-standard-
                                                            deviation contours (d' = 1 for the bound) at their
                                                            angular size; ellipses centred on the far side are
                                                            omitted and the far-side parts of the others run
                                                            along the outline (paper)
"""
from __future__ import annotations

import math
from io import BytesIO
from pathlib import Path

import h5py
import matplotlib
import numpy as np
from PIL import Image, ImageChops

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import fisher_lib as F

ROOT = Path(__file__).resolve().parents[1]
TENSOR_NPZ = ROOT / "results" / "evaluation" / "analysis" / "median_reference_tensors.npz"
OBSERVER_NPZ = ROOT / "results" / "evaluation" / "analysis" / "matched_observer.npz"
BARUMERLI_MAT = ROOT / "results" / "audits" / "barumerli_response_covariance_16k.mat"
PLOTTED_CSV = ROOT / "matlab" / "postprocessing" / "plotted_directions.csv"
OUT = ROOT / "paper" / "figures"
CHI2_2_95 = 5.991464547107979
COLOUR = (0.12, 0.37, 0.72)
BLACK = (0.08, 0.08, 0.08)


def local_tangent_basis(r: np.ndarray) -> np.ndarray:
    aux = np.array([0.0, 1.0, 0.0]) if abs(r[2]) > 0.9 else np.array([0.0, 0.0, 1.0])
    u1 = np.cross(aux, r)
    u1 /= np.linalg.norm(u1)
    u2 = np.cross(r, u1)
    u2 /= np.linalg.norm(u2)
    return np.column_stack([u1, u2])


def azel_to_cart(az: float, el: float) -> np.ndarray:
    a, e = math.radians(az), math.radians(el)
    return np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])


def ellipse_curve(r: np.ndarray, cov_rad2: np.ndarray, scale: float, n: int = 150) -> np.ndarray:
    w, v = np.linalg.eigh(0.5 * (cov_rad2 + cov_rad2.T))
    if np.any(w <= 0):
        raise ValueError("covariance is not positive definite")
    t = np.linspace(0.0, 2.0 * math.pi, n)
    offsets = local_tangent_basis(r) @ (v @ (np.sqrt(w)[:, None] * np.vstack([np.cos(t), np.sin(t)]))) * scale
    d = np.linalg.norm(offsets, axis=0)
    pts = np.cos(d)[:, None] * r[None, :] + (np.sin(d) / np.maximum(d, 1e-12))[:, None] * offsets.T
    return pts / np.linalg.norm(pts, axis=1, keepdims=True)


def visible_runs(points: np.ndarray, camera: np.ndarray) -> list[np.ndarray]:
    """Camera-facing runs of a closed curve on the unit sphere, each extended to its exact crossings of the limb."""
    d = points @ camera
    if np.all(d > 0):
        return [np.vstack([points, points[:1]])]
    if np.all(d <= 0):
        return []
    k = int(np.flatnonzero(d <= 0)[0])
    points, d = np.roll(points, -k, axis=0), np.roll(d, -k)
    runs, i, n = [], 0, len(points)
    while i < n:
        if d[i] > 0:
            j = i
            while j + 1 < n and d[j + 1] > 0:
                j += 1
            run = [points[i:j + 1]]
            for a_, b_, pos in ((i - 1, i, 0), (j, (j + 1) % n, 1)):
                t = d[a_] / (d[a_] - d[b_])
                q = points[a_] + t * (points[b_] - points[a_])
                run.insert(0 if pos == 0 else len(run), (q / np.linalg.norm(q))[None])
            runs.append(np.concatenate(run))
            i = j + 1
        else:
            i += 1
    return runs


def clamp_to_limb(points: np.ndarray, camera: np.ndarray) -> np.ndarray:
    """Closed curve with its far-side points moved onto the limb, the great circle normal to the camera."""
    d = points @ camera
    q = np.where((d < 0)[:, None], points - d[:, None] * camera, points)
    q = q / np.linalg.norm(q, axis=1, keepdims=True)
    return np.vstack([q, q[:1]])


def render_view(positions, layers, view_az, dpi=600) -> Image.Image:
    """Orthographic view from azimuth view_az at zero elevation (listener's left to the right at azimuth 0).
    layers: list of (covariances in rad^2, colour, line width, scale), drawn in order. Only the camera-facing
    hemisphere is drawn: a 15-degree graticule, the outline, and each ellipse whose centre faces the camera, with
    its far-side part drawn along the outline."""
    radius = 10.0
    camera = azel_to_cart(view_az, 0.0)
    right = np.array([-math.sin(math.radians(view_az)), math.cos(math.radians(view_az)), 0.0])
    up = np.array([0.0, 0.0, 1.0])
    fig = plt.figure(figsize=(4.0, 4.0), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(-10.6, 10.6)
    ax.set_ylim(-10.6, 10.6)
    ax.set_aspect("equal")
    ax.set_axis_off()
    outline = plt.Circle((0, 0), radius, transform=ax.transData)

    def draw(points, colour, width, z):
        for run in visible_runs(points, camera):
            line, = ax.plot(radius * run @ right, radius * run @ up, color=colour, linewidth=width, zorder=z,
                            solid_capstyle="butt", solid_joinstyle="round")
            line.set_clip_path(outline)

    fine = np.radians(np.arange(0.0, 360.0, 0.25))
    for lon in np.radians(np.arange(0, 360, 15)):
        lat = np.radians(np.arange(-90.0, 90.25, 0.25))
        draw(np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], (0.85, 0.85, 0.85), 0.35, 1)
    for lat in np.radians(np.arange(-75, 90, 15)):
        draw(np.c_[np.cos(lat) * np.cos(fine), np.cos(lat) * np.sin(fine), np.full_like(fine, np.sin(lat))],
             (0.85, 0.85, 0.85), 0.35, 1)
    ax.add_patch(plt.Circle((0, 0), radius, fill=False, edgecolor=(0.7, 0.7, 0.7), linewidth=0.5, zorder=1))
    for z, (covs, colour, width, scale) in enumerate(layers, start=2):
        for (az, el), cov in zip(positions, covs):
            centre = azel_to_cart(az, el)
            if centre @ camera <= 0:
                continue
            q = clamp_to_limb(ellipse_curve(centre, cov, scale, n=1440)[:-1], camera)
            ax.plot(radius * q @ right, radius * q @ up, color=colour, linewidth=width, zorder=z,
                    solid_joinstyle="round")
    buf = BytesIO()
    fig.savefig(buf, dpi=dpi, facecolor="white")      # fixed canvas: identical scale in every panel
    plt.close(fig)
    buf.seek(0)
    return Image.open(buf).convert("RGB")


def contact_sheet(positions, covs, scale, path: Path, views=(0.0, 90.0, 180.0, 270.0)) -> list:
    panels = [render_view(positions, [(covs, COLOUR, 1.05, scale)], view) for view in views]
    union = None
    for p in panels:
        bbox = ImageChops.difference(p, Image.new("RGB", p.size, "white")).getbbox()
        union = bbox if union is None else (min(union[0], bbox[0]), min(union[1], bbox[1]),
                                            max(union[2], bbox[2]), max(union[3], bbox[3]))
    m = 8
    crop = (max(0, union[0] - m), max(0, union[1] - m), union[2] + m, union[3] + m)
    panels = [p.crop(crop) for p in panels]       # same crop for all panels
    gap = 10
    sheet = Image.new("RGB", (sum(p.width for p in panels) + gap * 3, panels[0].height), "white")
    x = 0
    for p in panels:
        sheet.paste(p, (x, 0))
        x += p.width + gap
    path.parent.mkdir(parents=True, exist_ok=True)
    sheet.save(path)
    return panels


def common_crop(panels: list[Image.Image], m: int = 8) -> list[Image.Image]:
    union = None
    for p in panels:
        bbox = ImageChops.difference(p, Image.new("RGB", p.size, "white")).getbbox()
        union = bbox if union is None else (min(union[0], bbox[0]), min(union[1], bbox[1]),
                                            max(union[2], bbox[2]), max(union[3], bbox[3]))
    crop = (max(0, union[0] - m), max(0, union[1] - m), union[2] + m, union[3] + m)
    return [p.crop(crop) for p in panels]


def overlay_row(layers, positions, path: Path, width_in: float) -> None:
    """Front (0 deg) and left (90 deg) views side by side, with every layer drawn on each; far-side parts of the
    ellipses run along the outline."""
    views = ((0.0, "Azimuth 0\u00b0"), (90.0, "Azimuth 90\u00b0"))
    panels = common_crop([render_view(positions, layers, v) for v, _ in views])
    h = width_in / 2 * 1.02 + 0.25
    fig, axes = plt.subplots(1, 2, figsize=(width_in, h))
    for ax, p, (_, title) in zip(axes, panels, views):
        ax.imshow(np.asarray(p))
        ax.set_axis_off()
        ax.set_title(title, fontsize=9)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1 - 0.25 / h, wspace=0.02)
    fig.savefig(path, dpi=600, facecolor="white")
    plt.close(fig)


def main() -> None:
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
                         "mathtext.fontset": "cm", "font.size": 9})
    plotted = np.loadtxt(PLOTTED_CSV, delimiter=",", skiprows=1)
    data = np.load(TENSOR_NPZ)
    azel = data["coordinates_azimuth_elevation_deg"]
    idx = []
    for az, el in plotted:
        d = np.abs(((azel[:, 0] - az + 180) % 360) - 180) + np.abs(azel[:, 1] - el)
        idx.append(int(np.argmin(d)))
    g = data["elementwise_median_fisher"][idx]
    assert np.all(np.linalg.eigvalsh(g) > 0), "median Fisher tensor not SPD"
    contact_sheet(plotted, np.linalg.inv(g), math.sqrt(CHI2_2_95), OUT / "median_crb_ellipses.png")

    rad2 = (math.pi / 180) ** 2
    obs = np.load(OBSERVER_NPZ)
    assert np.allclose(obs["plotted_azel_deg"], plotted)
    B = np.median(np.linalg.inv(obs["fisher"] + F.ETA * np.eye(2)), axis=0)
    with h5py.File(BARUMERLI_MAT, "r") as f:
        cov = np.asarray(f["covariance"][()])          # (subject, dir, 2, 2) in deg^2
    R = np.nanmedian(cov, axis=0) * rad2
    assert np.all(np.isfinite(R)), "a direction has no local responses in any subject"
    contact_sheet(plotted, R, 1.0, OUT / "median_barumerli_map_response_covariance.png")

    path = OUT / "ellipse_comparison.png"
    overlay_row([(R, COLOUR, 1.05, 1.0), (B, BLACK, 1.05, 1.0)], plotted, path, 7.0)
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
