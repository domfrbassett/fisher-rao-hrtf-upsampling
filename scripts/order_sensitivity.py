"""Mean AIRM, method rankings and reference thresholds at each stored SH order.

Reads the per-subject tensor files of one or more runs (default results/evaluation_orders*, written by
run_evaluation("orders", ...)); a file found in several runs is taken from the last. Tensors are
recomputed from the per-family Gram matrices at sigma_mon = 1.25 dB, or at --sigma-mon, which adds the
suffix _mon<value> to the output names.
Usage: python scripts/order_sensitivity.py ["results/evaluation_orders_w*" ...] [--sigma-mon 2.62]

Outputs (results/evaluation/analysis/):
  order_sensitivity_rows.csv        mean AIRM per subject x method x retention level x order
  order_sensitivity_cells.csv       cohort mean per method x retention level x order, with rank
  order_sensitivity_tau.csv         Kendall tau of each order's ranking with the order-6 ranking
  order_sensitivity_thresholds.csv  cohort-median d'=1 thresholds of the dense reference by order
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

import fisher_lib as F

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results" / "evaluation" / "analysis"
FILE = re.compile(r"(?P<method>.+)_N(?P<n>\d{3})_metric_tensor\.mat$")


def subject_files(patterns):
    files = {}
    for pat in patterns:
        for root in sorted(REPO.glob(pat)):
            for d in sorted((root / "metric_tensors").glob("subject_*")):
                sub = files.setdefault(int(d.name.split("_")[1]), {})
                for p in sorted(d.glob("*_metric_tensor.mat")):
                    sub[p.name] = p
    return files


def nearest(azel, az, el):
    return int(np.argmin(np.hypot(azel[:, 0] - az, azel[:, 1] - el)))


def collect(patterns, sigma_mon):
    rows, thr = [], []
    for sid, files in subject_files(patterns).items():
        ref = F.read_tensor_file(files["reference_metric_tensor.mat"], all_orders=True)
        orders = ref["orders"]
        front, side = nearest(ref["azel"], 0, 0), nearest(ref["azel"], 90, 0)
        for o in orders:
            g = F.tensor_from_gram(ref["gram"], o, sigma_mon, orders=orders)
            thr.append({"subjectId": sid, "order": o,
                        "az0_horizontal": float(F.threshold_deg(g[front], np.array([1.0, 0.0]))),
                        "az0_vertical": float(F.threshold_deg(g[front], np.array([0.0, 1.0]))),
                        "az90_horizontal": float(F.threshold_deg(g[side], np.array([1.0, 0.0])))})
        for name, p in sorted(files.items()):
            m = FILE.match(name)
            if not m:
                continue
            rec = F.read_tensor_file(p, all_orders=True)
            if rec["gram"] is None:
                continue
            for o in (o for o in orders if o in rec["orders"]):
                g = F.tensor_from_gram(ref["gram"], o, sigma_mon, orders=orders)
                gh = F.tensor_from_gram(rec["gram"], o, sigma_mon, orders=rec["orders"])
                rows.append({"subjectId": sid, "method": m["method"], "N": int(m["n"]), "order": o,
                             "meanAIRM": float(F.airm(g, gh).mean())})
    return pd.DataFrame(rows), pd.DataFrame(thr)


def write(rows, thr, sigma_mon):
    cells = rows.groupby(["N", "order", "method"]).meanAIRM.agg(["mean", "count"]).reset_index()
    cells["rank"] = cells.groupby(["N", "order"])["mean"].rank(method="min").astype(int)
    tau = []
    for (n, o), c in cells.groupby(["N", "order"]):
        base = cells[(cells.N == n) & (cells.order == 6)].set_index("method")["mean"]
        cur = c.set_index("method")["mean"].reindex(base.index)
        tau.append({"N": n, "order": o, "kendall_tau_vs_order6": float(kendalltau(base, cur).statistic),
                    "same_ranking_as_order6": bool((base.rank() == cur.rank()).all())})
    OUT.mkdir(parents=True, exist_ok=True)
    sfx = "" if sigma_mon == F.SIGMA["mon"] else f"_mon{sigma_mon:g}"
    rows.to_csv(OUT / f"order_sensitivity_rows{sfx}.csv", index=False)
    cells.to_csv(OUT / f"order_sensitivity_cells{sfx}.csv", index=False)
    pd.DataFrame(tau).to_csv(OUT / f"order_sensitivity_tau{sfx}.csv", index=False)
    thr.groupby("order").median().drop(columns="subjectId").reset_index().to_csv(
        OUT / f"order_sensitivity_thresholds{sfx}.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("patterns", nargs="*", default=["results/evaluation_orders*"])
    ap.add_argument("--sigma-mon", type=float, default=F.SIGMA["mon"])
    a = ap.parse_args()
    write(*collect(a.patterns, a.sigma_mon), a.sigma_mon)
