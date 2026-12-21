"""Shape of the localisation observer's response covariance against the Cramer-Rao bound.

At the 96 directions of the ellipse figure, for each of the 41 subjects: the axis ratio (square root of the
eigenvalue ratio) of the simulated response covariance and of the inverse reference Fisher tensor (SH order 6,
sigma_mon = 1.25 dB), and the angle between their major axes where the response covariance has an axis ratio
above 1.2.

Inputs: results/audits/barumerli_response_covariance_16k.mat, the reference tensor files in
results/evaluation/metric_tensors/.
Output: results/evaluation/analysis/response_covariance_shape.json
"""
from __future__ import annotations

import json

import h5py
import numpy as np

import fisher_lib as F
import plot_ellipse_figures as P

ELONGATED = 1.2


def axis_ratio(m: np.ndarray) -> np.ndarray:
    ev = np.linalg.eigvalsh(m)
    return np.sqrt(ev[..., 1] / ev[..., 0])


def major_axis(m: np.ndarray) -> np.ndarray:
    return np.linalg.eigh(m)[1][..., :, 1]


def main():
    plotted = np.loadtxt(P.PLOTTED_CSV, delimiter=",", skiprows=1)
    with h5py.File(P.BARUMERLI_MAT, "r") as f:
        cov = np.asarray(f["covariance"][()])
        subjects = np.asarray(f["subjects"][()]).ravel().astype(int)
        azel = np.asarray(f["plottedAzElDeg"][()]).T
    assert np.allclose(azel, plotted)
    bound = []
    for sid in subjects:
        ref = F.read_tensor_file(P.ROOT / "results" / "evaluation" / "metric_tensors" / f"subject_{sid:04d}" /
                                 "reference_metric_tensor.mat")
        d = np.abs(((ref["azel"][:, 0][None] - plotted[:, :1] + 180) % 360) - 180) + \
            np.abs(ref["azel"][:, 1][None] - plotted[:, 1:])
        g = F.tensor_from_gram(ref["gram"], 6, F.SIGMA["mon"])[d.argmin(1)]
        bound.append(np.linalg.inv(g + F.ETA * np.eye(2)))
    bound = np.array(bound)
    ok = np.all(np.isfinite(cov.reshape(*cov.shape[:2], -1)), axis=-1)
    r_resp, r_bound = axis_ratio(cov[ok]), axis_ratio(bound[ok])
    ang = np.degrees(np.arccos(np.clip(np.abs(np.sum(major_axis(cov[ok]) * major_axis(bound[ok]), -1)), 0, 1)))
    out = {
        "subjects": int(len(subjects)), "directions": int(len(plotted)), "cases": int(ok.sum()),
        "response_axis_ratio_median": float(np.median(r_resp)),
        "response_axis_ratio_iqr": [float(q) for q in np.percentile(r_resp, [25, 75])],
        "bound_axis_ratio_median": float(np.median(r_bound)),
        "bound_axis_ratio_iqr": [float(q) for q in np.percentile(r_bound, [25, 75])],
        "elongated_threshold": ELONGATED,
        "fraction_response_elongated": float(np.mean(r_resp > ELONGATED)),
        "major_axis_angle_deg_median_where_elongated": float(np.median(ang[r_resp > ELONGATED])),
    }
    path = P.ROOT / "results" / "evaluation" / "analysis" / "response_covariance_shape.json"
    path.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
