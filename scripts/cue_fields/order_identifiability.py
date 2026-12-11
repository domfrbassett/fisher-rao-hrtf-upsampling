"""Dependence of the dense reference Fisher tensor on SH order, and what the measured grid determines.

For each head (SONICOM SOFA files in FISHERRAO_DATASET_ROOT, cues from cue_pipeline at sigma_mon = 1.25 dB):
  - rank and condition number of the least-squares SH basis on the measured directions;
  - pointwise AIRM between the reference tensors at successive orders;
  - d'=1 thresholds in front (azimuth, elevation) and at 90 deg azimuth;
  - ten-fold cross-validation of the cue difference between each direction and its nearest measured
    neighbour: both directions held out, difference predicted from the SH fit of the rest, error as the
    d' between predicted and measured differences.
Usage: python order_identifiability.py
Output: results/evaluation/analysis/cue_fields/order_identifiability.json
"""
import json
import os
import re

import numpy as np

import cue_pipeline as cp

ORDERS = [4, 6, 8, 9, 10, 11, 12, 15]
EXCLUDED = {203}
N_FOLDS = 10


def airm(a, b, eta=1e-6):
    eye = np.eye(2)
    li = np.linalg.inv(np.linalg.cholesky(a + eta * eye))
    s = li @ (b + eta * eye) @ np.swapaxes(li, -1, -2)
    lam = np.maximum(np.linalg.eigvalsh(0.5 * (s + np.swapaxes(s, -1, -2))), 1e-12)
    return np.sqrt(np.sum(np.log(lam) ** 2, -1))


def main():
    ids = sorted({int(m) for f in os.listdir(cp.SOFA_ROOT) for m in re.findall(r"P(\d{4})", f)} - EXCLUDED)
    first = cp.extract_cues(ids[0])
    r, azel, fam = first[0], first[1], first[3]
    sig = cp.sigma_vec(fam)
    Y = {L: cp.real_sh(r, L)[0] for L in ORDERS}
    sv = {L: np.linalg.svd(Y[L], compute_uv=False) for L in ORDERS}
    front = int(np.argmin(np.hypot(azel[:, 0], azel[:, 1])))
    side = int(np.argmin(np.hypot(azel[:, 0] - 90, azel[:, 1])))
    cosd = np.clip(r @ r.T, -1, 1)
    np.fill_diagonal(cosd, -2)
    pairs = np.unique(np.sort(np.stack([np.arange(len(r)), np.argmax(cosd, 1)], 1), 1), axis=0)
    fold = np.random.default_rng(0).integers(0, N_FOLDS, len(pairs))
    tensors = {L: [] for L in ORDERS}
    thr = {L: [] for L in ORDERS}
    err = {L: [] for L in ORDERS}
    meas = []
    for sid in ids:
        q = (first[2] if sid == ids[0] else cp.extract_cues(sid)[2]) / sig
        meas.append(np.linalg.norm(q[pairs[:, 1]] - q[pairs[:, 0]], axis=1))
        for L in ORDERS:
            J = cp.tangent_jacobian(np.linalg.lstsq(Y[L], q, rcond=None)[0], r, L)
            g = np.einsum("nmi,nmj->nij", J, J)
            tensors[L].append(g)
            thr[L].append([np.degrees(g[front, 0, 0] ** -0.5), np.degrees(g[front, 1, 1] ** -0.5),
                           np.degrees(g[side, 0, 0] ** -0.5)])
            e = np.empty(len(pairs))
            for k in range(N_FOLDS):
                p = pairs[fold == k]
                keep = np.setdiff1d(np.arange(len(r)), p.ravel())
                c = np.linalg.lstsq(Y[L][keep], q[keep], rcond=None)[0]
                e[fold == k] = np.linalg.norm((Y[L][p[:, 1]] - Y[L][p[:, 0]]) @ c - (q[p[:, 1]] - q[p[:, 0]]), axis=1)
            err[L].append(e)
    out = {"n_heads": len(ids), "n_directions": len(r), "lowest_elevation_deg": float(azel[:, 1].min()),
           "neighbour_spacing_deg_median": float(np.median(np.degrees(np.arccos(np.sum(r[pairs[:, 0]] * r[pairs[:, 1]], 1))))),
           "neighbour_difference_measured_dprime_median": float(np.median(meas)), "orders": {}}
    for i, L in enumerate(ORDERS):
        row = {"n_coefficients": (L + 1) ** 2, "rank": int(np.sum(sv[L] > sv[L][0] * len(r) * np.finfo(float).eps)),
               "condition_number": float(sv[L][0] / sv[L][-1]),
               "threshold_deg_median": dict(zip(["az0_horizontal", "az0_vertical", "az90_horizontal"],
                                                np.median(thr[L], 0).tolist())),
               "neighbour_difference_cv_error_dprime_median": float(np.median(err[L]))}
        if i:
            a = np.array([airm(t, tp) for t, tp in zip(tensors[L], tensors[ORDERS[i - 1]])])
            row["airm_to_previous_order"] = {"from": ORDERS[i - 1], "median": float(np.median(a)), "mean": float(a.mean())}
        out["orders"][L] = row
    cp.OUT.mkdir(parents=True, exist_ok=True)
    (cp.OUT / "order_identifiability.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
