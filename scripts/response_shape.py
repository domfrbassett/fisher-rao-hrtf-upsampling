"""Shape of the localisation observer's response covariance against the Cramer-Rao bound.

At the 96 directions of the ellipse figure, for each of the 41 subjects: the axis ratio (square root of the
eigenvalue ratio) of the simulated response covariance and of the inverse reference Fisher tensor (SH order 6,
sigma_mon = 1.25 dB), and the angle between their major axes where the response covariance has an axis ratio
above 1.2. Also the axis ratio of the response covariance of the same observer given the tensor's own cue field
and noise (scripts/matched_observer.py), and, for subject 10, the ratio of its standard deviations along the
bound's axes to those of the MATLAB toolbox run of the same simulation (run_evaluation("observer", 10, ...)).

Inputs: results/audits/barumerli_response_covariance_16k.mat, the reference tensor files in
results/evaluation/metric_tensors/, results/evaluation/analysis/matched_observer.npz,
results/audits/matched_observer_matlab_subject_0010.mat.
Output: results/evaluation/analysis/response_covariance_shape.json
"""
from __future__ import annotations

import json

import h5py
import numpy as np

import fisher_lib as F
import plot_ellipse_figures as P

ELONGATED = 1.2
SAME_CUE = P.ROOT / "results" / "evaluation" / "analysis" / "matched_observer.npz"
SAME_CUE_MATLAB = P.ROOT / "results" / "audits" / "matched_observer_matlab_subject_0010.mat"


def axis_ratio(m: np.ndarray) -> np.ndarray:
    ev = np.linalg.eigvalsh(m)
    return np.sqrt(ev[..., 1] / ev[..., 0])


def major_axis(m: np.ndarray) -> np.ndarray:
    return np.linalg.eigh(m)[1][..., :, 1]


def sd_ratio(cov: np.ndarray, bound: np.ndarray) -> np.ndarray:
    """Standard deviation of cov over that of bound along the bound's (minor, major) axes."""
    _, u = np.linalg.eigh(bound)
    num = np.einsum("...ia,...ij,...ja->...a", u, cov, u)
    den = np.einsum("...ia,...ij,...ja->...a", u, bound, u)
    return np.sqrt(num / den)


def summary(x: np.ndarray) -> dict:
    return {"median": float(np.median(x)), "iqr": [float(q) for q in np.percentile(x, [25, 75])]}


def same_cue(fisher_by_subject: dict) -> dict:
    d = np.load(SAME_CUE)
    sids = [int(s) for s in d["subjects"]]
    cov = d["covariance"]
    ok = np.all(np.isfinite(cov.reshape(*cov.shape[:2], -1)), axis=-1)
    stored = np.array([fisher_by_subject[s] for s in sids])
    out = {"subjects": len(sids), "cases": int(ok.sum()),
           "fisher_tensor_relative_difference_from_reference_files":
               float(np.max(np.abs(d["fisher"] - stored)) / np.max(np.abs(stored))),
           "response_axis_ratio": summary(axis_ratio(cov[ok]))}
    with h5py.File(SAME_CUE_MATLAB, "r") as f:
        assert np.allclose(np.asarray(f["directionsCartesian"][()]).T, d["target_cart"])
        mat = np.asarray(f["result"]["full"]["covariance"][()])
    k = sids.index(10)
    b10 = np.linalg.inv(d["fisher"][k] + F.ETA * np.eye(2)) * (180 / np.pi) ** 2
    r = sd_ratio(cov[k], b10) / sd_ratio(mat, b10)
    out["subject_10_sd_ratio_python_over_matlab"] = {"minor": summary(r[:, 0]), "major": summary(r[:, 1])}
    return out


def main():
    plotted = np.loadtxt(P.PLOTTED_CSV, delimiter=",", skiprows=1)
    with h5py.File(P.BARUMERLI_MAT, "r") as f:
        cov = np.asarray(f["covariance"][()])
        subjects = np.asarray(f["subjects"][()]).ravel().astype(int)
        azel = np.asarray(f["plottedAzElDeg"][()]).T
    assert np.allclose(azel, plotted)
    bound, fisher = [], {}
    for sid in subjects:
        ref = F.read_tensor_file(P.ROOT / "results" / "evaluation" / "metric_tensors" / f"subject_{sid:04d}" /
                                 "reference_metric_tensor.mat")
        d = np.abs(((ref["azel"][:, 0][None] - plotted[:, :1] + 180) % 360) - 180) + \
            np.abs(ref["azel"][:, 1][None] - plotted[:, 1:])
        g = F.tensor_from_gram(ref["gram"], 6, F.SIGMA["mon"])[d.argmin(1)]
        fisher[int(sid)] = g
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
        "same_cue_observer": same_cue(fisher),
    }
    path = P.ROOT / "results" / "evaluation" / "analysis" / "response_covariance_shape.json"
    path.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
