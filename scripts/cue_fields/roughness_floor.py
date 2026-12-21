"""Whether a constant noise contribution explains the slow growth of d'^2 with azimuthal separation.

Measurement noise independent between directions adds the same amount to the expected d'^2 at every
separation. For each subject and cue family, three models of the azimuthal d'^2 at 5-40 deg
(roughness_subject.csv) are fitted by least squares in ln d'^2:
  power law          d'^2 = k delta^b
  smooth + floor     d'^2 = a delta^2 + c        (a, c >= 0)
  power + floor      d'^2 = a delta^b + c        (a, c >= 0, 0.1 <= b <= 2.5)

Output: results/evaluation/analysis/cue_fields/roughness_floor.csv, the median over subjects of the rms
residual of ln d'^2 for each model, the fitted exponent b of the power + floor model, and the floor c as a
fraction of d'^2 at 5 deg.
"""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import cue_pipeline as cp

subj = pd.read_csv(cp.OUT / "roughness_subject.csv")
SEP = [5, 10, 15, 20, 30, 40]
delta = np.radians(SEP)

rows = []
for (cue, axis), g in subj.groupby(["cue", "axis"], sort=False):
    if axis != "azimuth":
        continue
    r_pow, r_floor, r_both, b_both, c_frac = [], [], [], [], []
    for _, r in g.iterrows():
        d2 = np.array([r[f"dprime2_over_delta2_{x}deg"] for x in SEP]) * delta ** 2
        y, x = np.log(d2), np.log(delta)
        b, lk = np.polyfit(x, y, 1)
        r_pow.append(np.sqrt(np.mean((lk + b * x - y) ** 2)))
        f = least_squares(lambda p: np.log(np.exp(p[0]) * delta ** 2 + np.exp(p[1])) - y,
                          [np.log(d2[-1] / delta[-1] ** 2), np.log(d2[0] / 2)])
        r_floor.append(np.sqrt(np.mean(f.fun ** 2)))
        h = least_squares(lambda p: np.log(np.exp(p[0]) * delta ** p[2] + np.exp(p[1])) - y,
                          [f.x[0], f.x[1] - 1, 2.0], bounds=([-50, -50, 0.1], [50, 50, 2.5]))
        r_both.append(np.sqrt(np.mean(h.fun ** 2)))
        b_both.append(h.x[2])
        c_frac.append(np.exp(h.x[1]) / d2[0])
    rows.append({"cue": cue, "axis": axis, "subjects": len(g), "separations_deg": "5-40",
                 "rms_log_resid_power_median": np.median(r_pow),
                 "rms_log_resid_smooth_floor_median": np.median(r_floor),
                 "rms_log_resid_power_floor_median": np.median(r_both),
                 "power_floor_exponent_median": np.median(b_both),
                 "power_floor_c_over_dprime2_5deg_median": np.median(c_frac)})
out = pd.DataFrame(rows)
out.to_csv(cp.OUT / "roughness_floor.csv", index=False)
print(out.to_string(index=False))
