"""Ten-fold cross-validation of spherical-harmonic fits to the observer's cue fields.

For each head, the transformed ITD, broadband ILD and PGE features of both ears (bayesian_listener front end,
0.7-16 kHz) at the measured directions are split into ten random folds. Each fold is predicted by the least-squares
SH fit of the other nine at order N, and the error at a held-out direction is the d' between measured and predicted
cue vectors under the paper's noise (ITD 0.569, ILD 1 dB, PGE 1.25 dB).
Usage: python scripts/sh_cross_validation.py --hrtf-dir DIR [--orders 4,6,...] [--output CSV]
Output: CSV of rms d' per head, order and cue family, and a JSON summary of medians over heads.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pyfar as pf
import sofar
from bayesian_listener.utils import compute_features
from bayesian_listener.resample import build_Y

REPO = Path(__file__).resolve().parents[1]
BAND = (700.0, 16000.0)
SIGMA = {"itd": 0.569, "ild": 1.0, "pge": 1.25}
N_FOLDS = 10


def cues(sofa_path):
    s = sofar.read_sofa(str(sofa_path), verbose=False)
    pos = np.asarray(s.SourcePosition)
    az, el = np.deg2rad(pos[:, 0]), np.deg2rad(pos[:, 1])
    coords = pf.Coordinates.from_spherical_elevation(az, el, np.ones(az.size))
    itd, ild, sc, _ = compute_features(np.asarray(s.Data_IR), coords, int(s.Data_SamplingRate), spectral_range=list(BAND))
    pge = np.maximum(np.diff(sc, axis=1), 0.0)
    q = np.hstack([itd / SIGMA["itd"], ild / SIGMA["ild"], pge[:, :, 0] / SIGMA["pge"], pge[:, :, 1] / SIGMA["pge"]])
    family = np.array(["itd", "ild"] + ["pge"] * (2 * pge.shape[1]))
    return np.c_[az, el], q, family


def cross_validate(dirs, q, family, order, seed=0):
    folds = np.random.default_rng(seed).permutation(len(dirs)) % N_FOLDS
    err = np.empty_like(q)
    for k in range(N_FOLDS):
        tr, te = folds != k, folds == k
        coef = np.linalg.pinv(build_Y(dirs[tr], order)) @ q[tr]
        err[te] = build_Y(dirs[te], order) @ coef - q[te]
    out = {"all": float(np.sqrt(np.mean(np.sum(err ** 2, axis=1))))}
    for f in ("itd", "ild", "pge"):
        out[f] = float(np.sqrt(np.mean(np.sum(err[:, family == f] ** 2, axis=1))))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hrtf-dir", type=Path, required=True)
    ap.add_argument("--orders", default="2,4,6,8,10,12,15,20")
    ap.add_argument("--output", type=Path, default=REPO / "results" / "evaluation" / "analysis" / "sh_cross_validation.csv")
    a = ap.parse_args()
    rows = []
    for f in sorted(a.hrtf_dir.rglob("*_FreeFieldCompMinPhase_48kHz.sofa")):
        head = f.name.split("_")[0]
        dirs, q, family = cues(f)
        for order in map(int, a.orders.split(",")):
            rows.append({"head": head, "order": order, **{f"rms_dprime_{k}": v for k, v in cross_validate(dirs, q, family, order).items()}})
        print(head, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.output, index=False)
    summary = {"heads": int(df["head"].nunique()), "n_folds": N_FOLDS, "band_hz": BAND, "noise": SIGMA,
               "median_rms_dprime": df.groupby("order").median(numeric_only=True).round(6).to_dict(orient="index")}
    a.output.with_suffix(".json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
