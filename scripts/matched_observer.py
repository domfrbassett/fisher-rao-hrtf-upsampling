"""Barumerli (2023) observer given the cue field and cue noise of the reference Fisher tensor.

Python form of matlab/run_matched_observer.m. For each of the 41 test subjects, the template and the targets
are the SH order 6 least-squares fit of the reference PGE, ILD and transformed-ITD features
(reference_cues.npz from scripts/cue_fields/extract_reference_cues.py), evaluated on a Fibonacci grid of
45,000 directions above the lowest measured elevation; the cue noise is sigma_mon = 1.25 dB, sigma_ILD = 1 dB,
sigma_ITD = 0.569. At the 96 directions of the ellipse figure, 300 noisy observations per direction are
decoded by MAP over the template with the toolbox's default prior, exp(-el^2 / (2 * 11.5^2)) with el in degrees,
and scattered with its default von Mises-Fisher sensorimotor noise, kappa = 1 / (14 deg in rad)^2, as in AMT
barumerli2023. Responses are mapped to the tangent basis of the target with the
spherical log map; the covariance uses local responses (great-circle error < 45 deg, at least 10). The
Fisher tensor of the same fit at the same directions is stored with them.

Usage: python scripts/matched_observer.py
Output: results/evaluation/analysis/matched_observer.npz
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "cue_fields"))
import cue_pipeline as cp  # noqa: E402

OUT = ROOT / "results" / "evaluation" / "analysis" / "matched_observer.npz"
PLOTTED = ROOT / "matlab" / "postprocessing" / "plotted_directions.csv"
L = 6
N_EXP = 300
GRID_SIZE = 45000
SIGMA_PRIOR_DEG = 11.5
SIGMA_MOTOR_DEG = 14.0
LOCAL_DEG = 45.0


def fibonacci(n: int) -> np.ndarray:
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    phi = np.pi * (1 + np.sqrt(5)) * i
    s = np.sqrt(1 - z ** 2)
    return np.c_[s * np.cos(phi), s * np.sin(phi), z]


def unit(azel_deg: np.ndarray) -> np.ndarray:
    a, e = np.radians(azel_deg[:, 0]), np.radians(azel_deg[:, 1])
    return np.c_[np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)]


def von_mises_fisher(mu: np.ndarray, kappa: float, rng: np.random.Generator) -> np.ndarray:
    """One draw per row of mu (n, 3) from the von Mises-Fisher distribution on the sphere."""
    n = len(mu)
    u = rng.random(n)
    w = 1 + np.log(u + (1 - u) * np.exp(-2 * kappa)) / kappa
    phi = 2 * np.pi * rng.random(n)
    aux = np.where(np.abs(mu[:, 2:3]) < 0.9, [[0, 0, 1]], [[0, 1, 0]])
    v1 = np.cross(mu, aux)
    v1 /= np.linalg.norm(v1, axis=1, keepdims=True)
    v2 = np.cross(mu, v1)
    s = np.sqrt(np.clip(1 - w ** 2, 0, None))[:, None]
    return w[:, None] * mu + s * (np.cos(phi)[:, None] * v1 + np.sin(phi)[:, None] * v2)


def local_covariance(resp: np.ndarray, r0: np.ndarray):
    """resp (dir, exp, 3) -> covariance (dir, 2, 2) in deg^2, local fraction (dir,)."""
    u1, u2 = cp.tangent_basis(r0)
    cov = np.full((len(r0), 2, 2), np.nan)
    frac = np.zeros(len(r0))
    for d in range(len(r0)):
        R = resp[d] / np.linalg.norm(resp[d], axis=1, keepdims=True)
        c = np.clip(R @ r0[d], -1, 1)
        ang = np.arccos(c)
        local = np.degrees(ang) < LOCAL_DEG
        P = R - c[:, None] * r0[d]
        v = P * (ang / np.maximum(np.linalg.norm(P, axis=1), np.finfo(float).eps))[:, None]
        xy = np.degrees(np.c_[v @ u1[d], v @ u2[d]])[local]
        frac[d] = local.mean()
        if local.sum() >= 10:
            cov[d] = np.cov(xy, rowvar=False)
    return cov, frac


def simulate(q: np.ndarray, r: np.ndarray, fam: np.ndarray, r0: np.ndarray, grid: np.ndarray, sid: int):
    coef = cp.fit_sh(r, q, L)
    w = 1 / cp.sigma_vec(fam)
    T = (cp.real_sh(grid, L)[0] @ coef) * w
    half_norm = 0.5 * np.sum(T ** 2, axis=1)
    mu = (cp.real_sh(r0, L)[0] @ coef) * w
    el = np.degrees(np.arcsin(np.clip(grid[:, 2], -1, 1)))
    log_prior = -0.5 * (el / SIGMA_PRIOR_DEG) ** 2
    fisher = cp.fisher_tensor(cp.tangent_jacobian(coef, r0, L), fam)

    rng = np.random.default_rng(sid)
    kappa = 1 / np.radians(SIGMA_MOTOR_DEG) ** 2
    responses = np.empty((len(r0), N_EXP, 3))
    for d in range(len(r0)):
        x = mu[d] + rng.standard_normal((N_EXP, len(mu[d])))
        responses[d] = von_mises_fisher(grid[np.argmax(x @ T.T - half_norm + log_prior, axis=1)], kappa, rng)
    return fisher, local_covariance(responses, r0)


def main() -> None:
    cues = np.load(cp.OUT / "reference_cues.npz")
    r, fam = cues["r"], cues["fam"]
    sids = sorted(int(k[2:]) for k in cues.files if k.startswith("q_"))
    assert sids == cp.TEST_IDS, "reference_cues.npz must hold the 41 test subjects"
    plotted = np.loadtxt(PLOTTED, delimiter=",", skiprows=1)
    idx = np.argmax(unit(plotted) @ r.T, axis=1)
    r0 = r[idx]
    grid = fibonacci(GRID_SIZE)
    grid = grid[grid[:, 2] > r[:, 2].min()]

    fisher, cov, loc = [], [], []
    for sid in sids:
        t = time.time()
        g, (c, lf) = simulate(cues[f"q_{sid}"], r, fam, r0, grid, sid)
        fisher.append(g); cov.append(c); loc.append(lf)
        print(f"subject {sid}: {time.time() - t:.0f} s", flush=True)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT, subjects=np.array(sids), plotted_azel_deg=plotted, target_index=idx,
                        target_cart=r0, template_directions=len(grid), experiments=N_EXP,
                        fisher=np.array(fisher), covariance=np.array(cov), local_fraction=np.array(loc))
    print(f"Wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
