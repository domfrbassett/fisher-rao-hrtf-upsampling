"""Mean AIRM, method rankings and reference thresholds at each stored SH order.

Reads the per-subject tensor files of one or more runs (default results/evaluation_orders*, written by
run_evaluation("orders", ...)); a subject found in several runs is taken from the last. Tensors are
recomputed from the per-family Gram matrices at sigma_mon = 1.25 dB.

Outputs (results/evaluation/analysis/):
  order_sensitivity_rows.csv        mean AIRM per subject x method x retention level x order
  order_sensitivity_cells.csv       cohort mean per method x retention level x order, with rank
  order_sensitivity_tau.csv         Kendall tau of each order's ranking with the order-6 ranking
  order_sensitivity_thresholds.csv  cohort-median d'=1 thresholds of the dense reference by order
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

import fisher_lib as F

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results" / "evaluation" / "analysis"
FILE = re.compile(r"(?P<method>.+)_N(?P<n>\d{3})_metric_tensor\.mat$")


def subject_folders(patterns):
    folders = {}
    for pat in patterns:
        for root in sorted(REPO.glob(pat)):
            for d in sorted((root / "metric_tensors").glob("subject_*")):
                folders[int(d.name.split("_")[1])] = d
    return folders


def nearest(azel, az, el):
    return int(np.argmin(np.hypot(azel[:, 0] - az, azel[:, 1] - el)))


def main(patterns):
    rows, thr = [], []
    for sid, d in subject_folders(patterns).items():
        ref = F.read_tensor_file(d / "reference_metric_tensor.mat")
        orders = ref["orders"]
        front, side = nearest(ref["azel"], 0, 0), nearest(ref["azel"], 90, 0)
        for o in orders:
            g = F.tensor_from_gram(ref["gram"], o, orders=orders)
            thr.append({"subjectId": sid, "order": o,
                        "az0_horizontal": float(F.threshold_deg(g[front], np.array([1.0, 0.0]))),
                        "az0_vertical": float(F.threshold_deg(g[front], np.array([0.0, 1.0]))),
                        "az90_horizontal": float(F.threshold_deg(g[side], np.array([1.0, 0.0])))})
        for p in sorted(d.glob("*_metric_tensor.mat")):
            m = FILE.match(p.name)
            if not m:
                continue
            rec = F.read_tensor_file(p)
            if rec["gram"] is None:
                continue
            for o in orders:
                g = F.tensor_from_gram(ref["gram"], o, orders=orders)
                gh = F.tensor_from_gram(rec["gram"], o, orders=rec["orders"])
                rows.append({"subjectId": sid, "method": m["method"], "N": int(m["n"]), "order": o,
                             "meanAIRM": float(F.airm(g, gh).mean())})
    rows = pd.DataFrame(rows)
    cells = rows.groupby(["N", "order", "method"]).meanAIRM.agg(["mean", "count"]).reset_index()
    cells["rank"] = cells.groupby(["N", "order"])["mean"].rank(method="min").astype(int)
    tau = []
    for (n, o), c in cells.groupby(["N", "order"]):
        base = cells[(cells.N == n) & (cells.order == 6)].set_index("method")["mean"]
        cur = c.set_index("method")["mean"].reindex(base.index)
        tau.append({"N": n, "order": o, "kendall_tau_vs_order6": float(kendalltau(base, cur).statistic),
                    "same_ranking_as_order6": bool((base.rank() == cur.rank()).all())})
    OUT.mkdir(parents=True, exist_ok=True)
    rows.to_csv(OUT / "order_sensitivity_rows.csv", index=False)
    cells.to_csv(OUT / "order_sensitivity_cells.csv", index=False)
    pd.DataFrame(tau).to_csv(OUT / "order_sensitivity_tau.csv", index=False)
    pd.DataFrame(thr).groupby("order").median().drop(columns="subjectId").reset_index().to_csv(
        OUT / "order_sensitivity_thresholds.csv", index=False)


if __name__ == "__main__":
    main(sys.argv[1:] or ["results/evaluation_orders*"])
