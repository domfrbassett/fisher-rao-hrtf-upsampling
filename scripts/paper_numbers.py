"""Register of the result numbers quoted in the paper: each with the stored result it comes from, the stored value,
and whether the value rounds to the number as printed. Values are read from results/; nothing is recomputed from
the tensors. The four tables are checked by regenerating them with write_tables.py and comparing.
Usage: python scripts/paper_numbers.py [--tex paper/Fisher_Rao_HRTF_Evaluation.tex] [--out results/paper_numbers.csv]
Output: the register as CSV; rows that fail are printed.
"""
from __future__ import annotations

import argparse
import ast
import csv
import json
import re
import sys
import tempfile
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EV = ROOT / "results" / "evaluation"
AN = EV / "analysis"
SH, MCA, NN, BARY, HF = "SUpDEq_SH", "SUpDEq_MCA", "SUpDEq_NN_MCA_6dB", "SUpDEq_Bary_MCA_6dB", "HRIR_Former"
METRIC = {"AIRM": "meanAIRM", "LSD": "LSDdB_16k", "ILD": "ILDErrorDb_16k", "lateral": "relativeLateralRMSErrorDeg",
          "polar": "relativeLocalPolarRMSErrorDeg", "quadrant": "relativeQuadrantErrorPercentagePoints"}


def csv_(name):
    return pd.read_csv(AN / name)


def entries():
    """(location, text in the paper, printed value, stored value, source)."""
    E = []
    add = lambda loc, text, printed, value, src: E.append((loc, text, printed, float(value), src))

    rows = pd.read_csv(EV / "full_evaluation_summary.csv")
    done = rows[rows.status == "completed"]
    cell = csv_("cell_summary.csv").set_index(["method", "N"])
    signed = csv_("signed_scale.csv").set_index(["method", "N"])
    dec = csv_("airm_decomposition.csv").set_index(["method", "N"])
    thr = csv_("thresholds_summary.csv")
    order = csv_("thresholds_by_order.csv").set_index(["sigma_mon", "sh_order"])
    corr = csv_("correlations.csv").set_index("metric")
    tm = csv_("template_matched_summary.csv").set_index(["method", "N"])
    rough = csv_("cue_fields/roughness_summary.csv").set_index(["cue", "axis"])
    energy = csv_("cue_fields/sparse_fit_energy.csv")
    bound = csv_("boundary_sensitivity_cells.csv").dropna(subset=["airm_all"])
    pge = json.loads((ROOT / "results" / "pge_calibration" / "pge_population_fits.summary.json").read_text())

    def c(m, n, col):
        return cell.loc[(m, n), col]

    def worse(n, a, b, metric):
        """Percentage of subjects for whom method a has the larger value of the metric than method b."""
        x = done[done.retainedDirections == n].pivot(index="subjectId", columns="method", values=METRIC[metric])
        return 100 * float(np.mean(x[a] > x[b]))

    # evaluation coverage (full_evaluation_summary.csv)
    add("V-A", "Of the 1,148 subject", "1148", len(rows), "full_evaluation_summary.csv, rows")
    add("V-A", "four retention levels, seven methods", "7", rows.method.nunique(), "the same, methods")
    add("V-A", "(41 subjects, four retention levels", "41", rows.subjectId.nunique(), "the same, subjects")
    add("V-A", "164 are not applicable", "164", (rows.status == "not_applicable").sum(), "the same, status not_applicable")
    add("V-A", "The remaining 984, across 24 method", "984", len(done), "the same, status completed")
    add("V-A", "The remaining 984, across 24 method", "24", done.groupby(["method", "retainedDirections"]).ngroups,
        "the same, method x N cells with completed rows")
    add("V-A", "none contained non-finite", "0", done.nonFiniteDirections.sum(), "the same, nonFiniteDirections summed")

    # mean AIRM (cell_summary.csv)
    by_airm = lambda n: cell.xs(n, level="N").meanAIRM.dropna().sort_values().index.tolist()
    t = "RANF gives the lowest mean AIRM at \\(N=19\\), \\(N=5\\), and \\(N=3\\) (0.55, 0.66, and 0.68)"
    for n, p in zip((19, 5, 3), ("0.55", "0.66", "0.68")):
        add("V-B", t, p, c("RANF", n, "meanAIRM"), f"cell_summary.csv meanAIRM, RANF N={n}")
        add("V-B", t, "1", float(by_airm(n)[0] == "RANF"), f"cell_summary.csv, RANF lowest meanAIRM at N={n}")
    add("V-B", "It is followed by FSP-AE at \\(N=19\\) (0.67)", "0.67", c("FSP_AE", 19, "meanAIRM"), "cell_summary.csv meanAIRM, FSP-AE N=19")
    add("V-B", "It is followed by FSP-AE at \\(N=19\\) (0.67)", "1", float(by_airm(19)[1] == "FSP_AE"), "cell_summary.csv, FSP-AE second at N=19")
    t = "by FSP-AE and HRIR-Former, which are close, at \\(N=5\\) (0.89 and 0.90)"
    add("V-B", t, "0.89", c("FSP_AE", 5, "meanAIRM"), "cell_summary.csv meanAIRM, FSP-AE N=5")
    add("V-B", t, "0.90", c(HF, 5, "meanAIRM"), "cell_summary.csv meanAIRM, HRIR-Former N=5")
    add("V-B", t, "1", float(set(by_airm(5)[1:3]) == {"FSP_AE", HF}), "cell_summary.csv, FSP-AE and HRIR-Former second and third at N=5")
    t = "by HRIR-Former at \\(N=3\\) (0.89, against 0.96 for FSP-AE)"
    add("V-B", t, "0.89", c(HF, 3, "meanAIRM"), "cell_summary.csv meanAIRM, HRIR-Former N=3")
    add("V-B", t, "0.96", c("FSP_AE", 3, "meanAIRM"), "cell_summary.csv meanAIRM, FSP-AE N=3")
    add("V-B", t, "1", float(by_airm(3)[1] == HF), "cell_summary.csv, HRIR-Former second at N=3")
    for m, p in ((NN, "0.476"), ("FSP_AE", "0.476"), ("RANF", "0.477")):
        add("V-B", "effectively tied (0.476, 0.476, and 0.477)", p, c(m, 100, "meanAIRM"), f"cell_summary.csv meanAIRM, {m} N=100")
    add("V-B", "SUpDEq-Bary-MCA and HRIR-Former follow at 0.58 and 0.66", "0.58", c(BARY, 100, "meanAIRM"), "cell_summary.csv meanAIRM, Bary N=100")
    add("V-B", "SUpDEq-Bary-MCA and HRIR-Former follow at 0.58 and 0.66", "0.66", c(HF, 100, "meanAIRM"), "cell_summary.csv meanAIRM, HRIR-Former N=100")
    add("V-B", "SUpDEq-Bary-MCA and HRIR-Former follow at 0.58 and 0.66", "1", float(by_airm(100)[3:5] == [BARY, HF]), "cell_summary.csv, Bary and HRIR-Former fourth and fifth at N=100")
    add("V-B", "mean AIRM values of 6.6 and 7.6", "6.6", c(SH, 3, "meanAIRM"), "cell_summary.csv meanAIRM, SH N=3")
    add("V-B", "mean AIRM values of 6.6 and 7.6", "7.6", c(MCA, 3, "meanAIRM"), "cell_summary.csv meanAIRM, MCA N=3")
    add("V-B", "median pointwise discrepancy is 6.3 and 7.2", "6.3", c(SH, 3, "medianDirectionAIRM"), "cell_summary.csv medianDirectionAIRM, SH N=3")
    add("V-B", "median pointwise discrepancy is 6.3 and 7.2", "7.2", c(MCA, 3, "medianDirectionAIRM"), "cell_summary.csv medianDirectionAIRM, MCA N=3")
    for m in (SH, MCA):
        add("V-B", "only 2.9\\% of directions are near-singular", "2.9", 100 * c(m, 3, "nearFloorProportion"),
            f"cell_summary.csv nearFloorProportion, {m} N=3")
    others = cell.drop(index=[(SH, 3), (MCA, 3)]).nearFloorProportion.dropna()
    add("V-B", "No other condition contains near-singular directions", "0", others.max(), "cell_summary.csv nearFloorProportion, max over other cells")

    # tensor components (cell_summary.csv, signed_scale.csv, airm_decomposition.csv)
    smooth = cell.loc[["RANF", "FSP_AE", HF, NN, BARY]].orientationDeg.dropna()
    add("V-B", "orientation errors of 7--14", "7", smooth.min(), "cell_summary.csv orientationDeg, min over RANF, FSP-AE, HRIR-Former, Natural, Bary")
    add("V-B", "orientation errors of 7--14", "14", smooth.max(), "the same, max")
    shb = cell.loc[[(m, n) for m in (SH, MCA) for n in (100, 19, 5)]].orientationDeg
    add("V-B", "rotate the principal axes by 16--22", "16", shb.min(), "cell_summary.csv orientationDeg, SH and MCA at N>=5, min")
    add("V-B", "rotate the principal axes by 16--22", "22", shb.max(), "the same, max")
    add("V-B", "from \\(-0.24\\) at \\(N=100\\)", "-0.24", signed.loc[("FSP_AE", 100), "signedLogDet"], "signed_scale.csv, FSP-AE N=100")
    add("V-B", "to \\(-0.93\\) at \\(N=3\\)", "-0.93", signed.loc[("FSP_AE", 3), "signedLogDet"], "signed_scale.csv, FSP-AE N=3")
    add("V-B", "\\(e^{0.93/2}\\approx1.6\\)", "1.6", np.exp(-signed.loc[("FSP_AE", 3), "signedLogDet"] / 2), "exp(-signedLogDet/2), FSP-AE N=3")
    hfs = signed.loc[HF].signedLogDet
    add("V-B", "(\\(-0.35\\) to \\(-0.39\\))", "-0.35", hfs.max(), "signed_scale.csv signedLogDet, HRIR-Former, max over N")
    add("V-B", "(\\(-0.35\\) to \\(-0.39\\))", "-0.39", hfs.min(), "the same, min")
    gain = signed.loc[[(m, n) for m in (SH, MCA) for n in (100, 19)]].fracMoreInfo
    add("V-B", "increase the Fisher information at 72--85\\% of directions", "72", 100 * gain.min(), "signed_scale.csv fracMoreInfo, SH and MCA at N=100, 19, min")
    add("V-B", "increase the Fisher information at 72--85\\% of directions", "85", 100 * gain.max(), "the same, max")
    ranf = signed.loc[[("RANF", n) for n in (3, 5, 19, 100)]].fracMoreInfo
    add("V-B", "43--53\\% of directions gain information", "43", 100 * ranf.min(), "signed_scale.csv fracMoreInfo, RANF, min over N")
    add("V-B", "43--53\\% of directions gain information", "53", 100 * ranf.max(), "the same, max")
    shape19 = 1 - dec.xs(19, level="N").scaleShare
    add("V-B", "at \\(N=19\\) (54--71\\%)", "54", 100 * shape19.min(), "airm_decomposition.csv 1 - scaleShare at N=19, min")
    add("V-B", "at \\(N=19\\) (54--71\\%)", "71", 100 * shape19.max(), "the same, max")

    # robustness (sensitivity_rankings.csv)
    s = csv_("sensitivity_rankings.csv")
    add("V-C", "to 2.62~dB (the value estimated", "2.62", pge["sigma_spectral_db"]["median"], "pge_population_fits.summary.json median")
    oc = {mon: csv_(f"order_sensitivity_cells{sfx}.csv") for mon, sfx in ((1.25, ""), (2.62, "_mon2.62"))}
    ident = json.loads((AN / "cue_fields" / "order_identifiability.json").read_text())
    orders = sorted(oc[1.25].order.unique())
    add("V-C", "at every SH order from 4 to 11", "4", min(orders), "order_sensitivity_cells.csv lowest order")
    add("V-C", "at every SH order from 4 to 11", "11", max(orders), "order_sensitivity_cells.csv highest order")
    full = [L for L, v in ident["orders"].items() if v["rank"] == v["n_coefficients"]]
    add("V-C", "Order 11 is the highest at which", "11", max(int(L) for L in full), "order_identifiability.json highest full-rank order")
    add("V-C", "determined by the 793 measured directions", "793", ident["n_directions"], "order_identifiability.json n_directions")
    add("V-C", "none of which lies below \\(-45^\\circ\\)", "-45", ident["lowest_elevation_deg"], "order_identifiability.json lowest_elevation_deg")
    add("V-C", "at order 12 the basis has rank 166 of 169", "166", ident["orders"]["12"]["rank"], "order_identifiability.json order 12 rank")
    add("V-C", "at order 12 the basis has rank 166 of 169", "169", ident["orders"]["12"]["n_coefficients"], "order_identifiability.json order 12 coefficients")
    best = pd.concat([c[c["rank"] == 1].assign(mon=m) for m, c in oc.items()])
    low = best[best.N <= 19]
    not_ranf = low[low.method != "RANF"]
    ranf_to = min(not_ranf.order) - 1
    t = "RANF has the lowest mean AIRM at \\(N=19\\), 5, and 3 at every order up to 8 at both noise weights"
    add("V-C", t, "8", ranf_to, "order_sensitivity_cells*.csv, highest order up to which RANF is rank 1 at N<=19 under both weights")
    add("abstract", "at 19, 5, and 3 retained directions at every spherical-harmonic order up to 8", "8", ranf_to, "the same")
    add("V-C", "above order 8, the first place among the neural methods changes", "8", ranf_to, "the same")
    add("V-C", "and at every order at 2.62~dB except order 11 at \\(N=3\\)", "1",
        float(set(map(tuple, not_ranf[not_ranf.mon == 2.62][["N", "order"]].values.tolist())) == {(3, 11)}),
        "order_sensitivity_cells_mon2.62.csv, (N, order) at N<=19 where RANF is not rank 1 = {(3, 11)}")
    hf_first = set(map(tuple, low[low.method == HF][["mon", "N", "order"]].values.tolist()))
    want = {(1.25, 19, 11), (1.25, 5, 11), (1.25, 3, 9), (1.25, 3, 10), (1.25, 3, 11), (2.62, 3, 11)}
    t = "HRIR-Former therefore has the lowest mean AIRM at order 11 at \\(N=19\\) and \\(N=5\\) and from order 9 at \\(N=3\\); at 2.62~dB, only at order 11 at \\(N=3\\)"
    add("V-C", t, "1", float(hf_first == want and set(not_ranf.method) == {HF}), "order_sensitivity_cells*.csv, rank-1 cells of HRIR-Former at N<=19; no other non-RANF rank 1")
    full = max(int(L) for L, v in ident["orders"].items() if v["rank"] == v["n_coefficients"])
    t = "so at order 11, the highest that the measured directions determine, it is the lowest at the primary noise weight"
    add("abstract", t, "11", full, "order_identifiability.json highest full-rank order")
    add("abstract", t, "1", float(all((1.25, n, full) in hf_first for n in (19, 5, 3))), "order_sensitivity_cells.csv, HRIR-Former rank 1 at that order, N=19, 5, 3")

    def swaps(n, o):
        """Method pairs ordered differently at order o than at order 6 (1.25 dB)."""
        c = oc[1.25]
        a = c[(c.N == n) & (c.order == 6)].set_index("method")["mean"]
        b = c[(c.N == n) & (c.order == o)].set_index("method")["mean"].reindex(a.index)
        ms = list(a.index)
        return {frozenset((x, y)) for i, x in enumerate(ms) for y in ms[i + 1:] if (a[x] - a[y]) * (b[x] - b[y]) < 0}
    sw = {n: set().union(*(swaps(n, o) for o in orders if o <= 8)) for n in (3, 5, 19)}
    t = "changes up to order 8 only through HRIR-Former, which changes places with FSP-AE at all three retention levels and with SUpDEq-Natural-MCA at \\(N=19\\)"
    add("V-C", t, "1", float(sw == {3: {frozenset((HF, "FSP_AE"))}, 5: {frozenset((HF, "FSP_AE"))},
                                    19: {frozenset((HF, "FSP_AE")), frozenset((HF, NN))}}),
        "order_sensitivity_cells.csv, pairs ordered differently at orders 4-8 than at order 6, N<=19")
    c19 = oc[1.25][oc[1.25].N == 19].pivot(index="order", columns="method", values="mean")
    add("V-C", "FSP-AE rises from 0.52 at order 4 to 1.49 at order 11", "0.52", c19.loc[4, "FSP_AE"], "order_sensitivity_cells.csv FSP-AE N=19 order 4")
    add("V-C", "FSP-AE rises from 0.52 at order 4 to 1.49 at order 11", "1.49", c19.loc[11, "FSP_AE"], "order_sensitivity_cells.csv FSP-AE N=19 order 11")
    add("V-C", "and RANF from 0.49 to 0.93", "0.49", c19.loc[4, "RANF"], "order_sensitivity_cells.csv RANF N=19 order 4")
    add("V-C", "and RANF from 0.49 to 0.93", "0.93", c19.loc[11, "RANF"], "order_sensitivity_cells.csv RANF N=19 order 11")
    add("V-C", "while HRIR-Former stays between 0.81 and 0.87", "0.81", c19[HF].min(), "order_sensitivity_cells.csv HRIR-Former N=19, min over orders")
    add("V-C", "while HRIR-Former stays between 0.81 and 0.87", "0.87", c19[HF].max(), "the same, max")
    add("V-C", "and SUpDEq-SH between 0.97 and 1.05", "0.97", c19["SUpDEq_SH"].min(), "order_sensitivity_cells.csv SUpDEq-SH N=19, min over orders")
    add("V-C", "and SUpDEq-SH between 0.97 and 1.05", "1.05", c19["SUpDEq_SH"].max(), "the same, max")
    add("V-C", "(FSP-AE, RANF, or SUpDEq-Natural-MCA)", "3", best[best.N == 100].method.nunique(), "order_sensitivity_cells*.csv distinct rank-1 methods at N=100")

    # signal and observer metrics (cell_summary.csv)
    ranf_lsd = cell.loc["RANF"].LSD
    add("V-D", "(2.8--4.2~dB over 20~Hz--16~kHz)", "2.8", ranf_lsd.min(), "cell_summary.csv LSD, RANF, min over N")
    add("V-D", "(2.8--4.2~dB over 20~Hz--16~kHz)", "4.2", ranf_lsd.max(), "the same, max")
    add("V-D", "increases only from 3.9 to 4.9~dB", "3.9", c("FSP_AE", 100, "LSD"), "cell_summary.csv LSD, FSP-AE N=100")
    add("V-D", "increases only from 3.9 to 4.9~dB", "4.9", c("FSP_AE", 3, "LSD"), "cell_summary.csv LSD, FSP-AE N=3")
    t = "HRIR-Former has a higher LSD than FSP-AE at every retention level (4.2--6.6~dB)"
    add("V-D", t, "4.2", cell.loc[HF].LSD.min(), "cell_summary.csv LSD, HRIR-Former, min over N")
    add("V-D", t, "6.6", cell.loc[HF].LSD.max(), "the same, max")
    add("V-D", t, "1", float((cell.loc[HF].LSD > cell.loc["FSP_AE"].LSD).all()), "cell_summary.csv LSD, HRIR-Former > FSP-AE at every N")
    t = "but a lower ILD error (0.8--1.5~dB, against 1.8--2.1~dB)"
    for m, lo, hi in ((HF, "0.8", "1.5"), ("FSP_AE", "1.8", "2.1")):
        add("V-D", t, lo, cell.loc[m].ILD.min(), f"cell_summary.csv ILD, {m}, min over N")
        add("V-D", t, hi, cell.loc[m].ILD.max(), "the same, max")
    add("V-D", t, "1", float((cell.loc[HF].ILD < cell.loc["FSP_AE"].ILD).all()), "cell_summary.csv ILD, HRIR-Former < FSP-AE at every N")
    rp = cell.loc["RANF"]["Relative local polar RMS"]
    add("V-D", "at every retention level (0.9--3.6", "0.9", rp.min(), "cell_summary.csv local polar, RANF, min")
    add("V-D", "at every retention level (0.9--3.6", "3.6", rp.max(), "the same, max")
    shp = cell.loc[[(SH, n) for n in (100, 19, 5)]]
    add("V-D", "(5.7--16.6\\(^\\circ\\))", "5.7", shp["Relative local polar RMS"].min(), "cell_summary.csv local polar, SH N>=5, min")
    add("V-D", "(5.7--16.6\\(^\\circ\\))", "16.6", shp["Relative local polar RMS"].max(), "the same, max")
    add("V-D", "quadrant-error increases of 14--51", "14", shp["Relative quadrant error"].min(), "cell_summary.csv quadrant, SH N>=5, min")
    add("V-D", "quadrant-error increases of 14--51", "51", shp["Relative quadrant error"].max(), "the same, max")
    for n, p in ((100, "9"), (19, "33"), (5, "32")):
        add("V-D", "(by 9, 33, and 32~pp", p, c(SH, n, "Relative quadrant error") - c(MCA, n, "Relative quadrant error"),
            f"cell_summary.csv quadrant, SH - MCA at N={n}")
    add("V-D", "adds a \\(13.7^\\circ\\) lateral error", "13.7", c(MCA, 3, "Relative lateral RMS"), "cell_summary.csv lateral, MCA N=3")
    fq, rq = cell.loc["FSP_AE"]["Relative quadrant error"], cell.loc["RANF"]["Relative quadrant error"]
    add("V-D", "it increases by 2.7--6.4~pp for FSP-AE", "2.7", fq.min(), "cell_summary.csv quadrant, FSP-AE, min")
    add("V-D", "it increases by 2.7--6.4~pp for FSP-AE", "6.4", fq.max(), "the same, max")
    add("V-D", "but by 5.0--11.5~pp for RANF", "5.0", rq.min(), "cell_summary.csv quadrant, RANF, min")
    add("V-D", "but by 5.0--11.5~pp for RANF", "11.5", rq.max(), "the same, max")
    hq = cell.loc[HF]["Relative quadrant error"]
    add("V-D", "and 5.0--16.2~pp for HRIR-Former", "5.0", hq.min(), "cell_summary.csv quadrant, HRIR-Former, min")
    add("V-D", "and 5.0--16.2~pp for HRIR-Former", "16.2", hq.max(), "the same, max")

    # metric relationships (correlations.csv)
    t = "Within a retention level, AIRM and LSD order about 16\\% of method pairs differently"
    add("abstract", t, "16", 50 * (1 - corr.loc["LSD", "withinTauMean"]), "(1 - tau)/2, correlations.csv LSD withinTauMean")
    t = "for seven reconstructions of 41 SONICOM subjects at four retention levels"
    add("abstract", t, "7", rows.method.nunique(), "full_evaluation_summary.csv methods")
    add("abstract", t, "41", rows.subjectId.nunique(), "full_evaluation_summary.csv subjects")
    add("abstract", t, "4", rows.retainedDirections.nunique(), "full_evaluation_summary.csv retention levels")
    add("V-E", "across the 24 method--retention means", "24", corr.loc["LSD", "nCells"], "correlations.csv nCells")
    code = (ROOT / "scripts" / "analyse_results.py").read_text()
    t = "the last two with 95\\% intervals from 1,000 and 300 resamples of subjects"
    add("V-E", t, "1000", re.search(r"def bootstrap_subjects\(df, fn, n_boot=(\d+)\)", code).group(1), "analyse_results.py, bootstrap_subjects default (row-wise intervals)")
    add("V-E", t, "300", re.search(r"within_condition_tau\(b, col\), n_boot=(\d+)\)", code).group(1), "analyse_results.py, within-condition intervals")
    add("V-E", "The across-condition association with LSD is strong (Spearman 0.91)", "0.91", corr.loc["LSD", "cellSpearman"], "correlations.csv LSD cellSpearman")
    add("V-E", "AIRM and LSD is 0.69 [0.67, 0.70]", "0.69", corr.loc["LSD", "withinTauMean"], "correlations.csv LSD withinTauMean")
    lo, hi = corr.loc["LSD", "withinTauCI"].strip("[]").split(",")
    add("V-E", "AIRM and LSD is 0.69 [0.67, 0.70]", "0.67", float(lo), "correlations.csv LSD withinTauCI")
    add("V-E", "AIRM and LSD is 0.69 [0.67, 0.70]", "0.70", float(hi), "the same")
    add("V-E", "and 0.53 [0.50, 0.56] (23\\%) for ILD error", "0.53", corr.loc["ILD", "withinTauMean"], "correlations.csv ILD withinTauMean")
    lo, hi = corr.loc["ILD", "withinTauCI"].strip("[]").split(",")
    add("V-E", "and 0.53 [0.50, 0.56] (23\\%) for ILD error", "0.50", float(lo), "correlations.csv ILD withinTauCI")
    add("V-E", "and 0.53 [0.50, 0.56] (23\\%) for ILD error", "0.56", float(hi), "the same")
    add("V-E", "order about 16\\% of method pairs differently", "16", 50 * (1 - corr.loc["LSD", "withinTauMean"]), "(1 - tau)/2, correlations.csv LSD withinTauMean")
    add("V-E", "and 0.53 [0.50, 0.56] (23\\%) for ILD error", "23", 50 * (1 - corr.loc["ILD", "withinTauMean"]), "(1 - tau)/2, correlations.csv ILD withinTauMean")
    for k, a, w in (("Relative lateral RMS", "0.95", "0.59"), ("Relative local polar RMS", "0.81", "0.54"),
                    ("Relative quadrant error", "0.73", "0.38")):
        add("V-E", "AIRM are 0.95 (lateral), 0.81 (local polar), and 0.73 (quadrant)", a, corr.loc[k, "cellSpearman"], f"correlations.csv {k} cellSpearman")
        add("V-E", "Kendall agreement is 0.59, 0.54, and 0.38", w, corr.loc[k, "withinTauMean"], f"correlations.csv {k} withinTauMean")

    # method pairs (full_evaluation_summary.csv rows, airm_decomposition.csv)
    t = "lowers LSD relative to SUpDEq-SH by 1.1, 4.3, and 2.0~dB"
    for n, p in ((100, "1.1"), (19, "4.3"), (5, "2.0")):
        add("V-E", t, p, c(SH, n, "LSD") - c(MCA, n, "LSD"), f"cell_summary.csv LSD, SH - MCA at N={n}")
    add("V-E", "for at least 95\\% of subjects", "95", min(worse(n, SH, MCA, "LSD") for n in (100, 19, 5)), "rows, % subjects with LSD SH > MCA, min over N=100, 19, 5")
    for n, p in ((100, "80"), (19, "98"), (5, "85")):
        add("V-E", "AIRM discrepancy for 80\\%, 98\\%, and 85\\% of subjects", p, worse(n, MCA, SH, "AIRM"), f"rows, % subjects with AIRM MCA > SH, N={n}")
    d = lambda n, col: dec.loc[(MCA, n), col] - dec.loc[(SH, n), col]
    add("V-E", "mostly scale at \\(N=100\\) (0.34 of 0.43)", "0.34", d(100, "scaleTerm"), "airm_decomposition.csv scaleTerm, MCA - SH, N=100")
    add("V-E", "mostly scale at \\(N=100\\) (0.34 of 0.43)", "0.43", d(100, "meanSquaredAIRM"), "airm_decomposition.csv meanSquaredAIRM, MCA - SH, N=100")
    add("V-E", "(0.38 of 0.69 and 0.31 of 0.45)", "0.38", d(19, "shapeTerm"), "shapeTerm, MCA - SH, N=19")
    add("V-E", "(0.38 of 0.69 and 0.31 of 0.45)", "0.69", d(19, "meanSquaredAIRM"), "meanSquaredAIRM, MCA - SH, N=19")
    add("V-E", "(0.38 of 0.69 and 0.31 of 0.45)", "0.31", d(5, "shapeTerm"), "shapeTerm, MCA - SH, N=5")
    add("V-E", "(0.38 of 0.69 and 0.31 of 0.45)", "0.45", d(5, "meanSquaredAIRM"), "meanSquaredAIRM, MCA - SH, N=5")
    add("V-E", "have the same mean LSD (3.24~dB)", "3.24", c(NN, 100, "LSD"), "cell_summary.csv LSD, Natural N=100")
    add("V-E", "have the same mean LSD (3.24~dB)", "3.24", c(BARY, 100, "LSD"), "cell_summary.csv LSD, Bary N=100")
    add("V-E", "the barycentric variant has the larger AIRM for 95\\% of subjects", "95", worse(100, BARY, NN, "AIRM"), "rows, % AIRM Bary > Natural, N=100")
    add("V-E", "(0.58 against 0.48)", "0.58", c(BARY, 100, "meanAIRM"), "cell_summary.csv meanAIRM, Bary N=100")
    add("V-E", "(0.58 against 0.48)", "0.48", c(NN, 100, "meanAIRM"), "cell_summary.csv meanAIRM, Natural N=100")
    add("V-E", "(0.13 of the 0.17 increase", "0.13", dec.loc[(BARY, 100), "shapeTerm"] - dec.loc[(NN, 100), "shapeTerm"], "airm_decomposition.csv shapeTerm, Bary - Natural, N=100")
    add("V-E", "(0.13 of the 0.17 increase", "0.17", dec.loc[(BARY, 100), "meanSquaredAIRM"] - dec.loc[(NN, 100), "meanSquaredAIRM"], "meanSquaredAIRM, Bary - Natural, N=100")
    add("V-E", "at \\(N=100\\) for every subject (3.88 against 3.24~dB)", "100", worse(100, "FSP_AE", BARY, "LSD"), "rows, % LSD FSP-AE > Bary, N=100")
    add("V-E", "at \\(N=100\\) for every subject (3.88 against 3.24~dB)", "3.88", c("FSP_AE", 100, "LSD"), "cell_summary.csv LSD, FSP-AE N=100")
    add("V-E", "at \\(N=100\\) for every subject (3.88 against 3.24~dB)", "3.24", c(BARY, 100, "LSD"), "cell_summary.csv LSD, Bary N=100")
    add("V-E", "yet lower AIRM for 98\\% of them", "98", worse(100, BARY, "FSP_AE", "AIRM"), "rows, % AIRM Bary > FSP-AE, N=100")
    add("V-E", "than SUpDEq-Natural-MCA for 98\\% of subjects (1.85 against 1.12~dB)", "98", worse(19, "FSP_AE", NN, "ILD"), "rows, % ILD FSP-AE > Natural, N=19")
    add("V-E", "than SUpDEq-Natural-MCA for 98\\% of subjects (1.85 against 1.12~dB)", "1.85", c("FSP_AE", 19, "ILD"), "cell_summary.csv ILD, FSP-AE N=19")
    add("V-E", "than SUpDEq-Natural-MCA for 98\\% of subjects (1.85 against 1.12~dB)", "1.12", c(NN, 19, "ILD"), "cell_summary.csv ILD, Natural N=19")
    add("V-E", "yet a smaller AIRM for 98\\%", "98", worse(19, NN, "FSP_AE", "AIRM"), "rows, % AIRM Natural > FSP-AE, N=19")
    t = "HRIR-Former has a smaller ILD error than FSP-AE for 90\\% of subjects at \\(N=19\\) and for every subject at \\(N=100\\)"
    add("V-E", t, "90", worse(19, "FSP_AE", HF, "ILD"), "rows, % ILD FSP-AE > HRIR-Former, N=19")
    add("V-E", t, "100", worse(100, "FSP_AE", HF, "ILD"), "rows, % ILD FSP-AE > HRIR-Former, N=100")
    add("V-E", "yet a larger AIRM for 90\\% and for every subject", "90", worse(19, HF, "FSP_AE", "AIRM"), "rows, % AIRM HRIR-Former > FSP-AE, N=19")
    add("V-E", "yet a larger AIRM for 90\\% and for every subject", "100", worse(100, HF, "FSP_AE", "AIRM"), "rows, % AIRM HRIR-Former > FSP-AE, N=100")
    t = "as does HRIR-Former for 93\\% of subjects at \\(N=19\\) and 80\\% at \\(N=100\\)"
    add("V-E", t, "93", worse(19, HF, "FSP_AE", "polar"), "rows, % local polar HRIR-Former > FSP-AE, N=19")
    add("V-E", t, "80", worse(100, HF, "FSP_AE", "polar"), "rows, % local polar HRIR-Former > FSP-AE, N=100")
    v = min(worse(n, SH, MCA, k) for n in (100, 19, 5) for k in ("polar", "quadrant"))
    add("V-E", "than SUpDEq-SH for at least 98\\% of subjects", "98", v, "rows, % SH > MCA in local polar and quadrant, min over N=100, 19, 5")
    add("V-E", "than SUpDEq-Natural-MCA for 98\\% of subjects and than FSP-AE", "98", worse(100, BARY, NN, "polar"), "rows, % local polar Bary > Natural, N=100")
    add("V-E", "and than FSP-AE for 93\\% at", "93", worse(100, BARY, "FSP_AE", "polar"), "rows, % local polar Bary > FSP-AE, N=100")
    add("V-E", "larger than FSP-AE for every subject at", "100", worse(19, NN, "FSP_AE", "polar"), "rows, % local polar Natural > FSP-AE, N=19")
    add("V-E", "RANF has lower AIRM than FSP-AE for at least 93\\%", "93", min(worse(n, "FSP_AE", "RANF", "AIRM") for n in (19, 5, 3)), "rows, % AIRM FSP-AE > RANF, min over N<=19")
    q = [worse(n, "RANF", "FSP_AE", "quadrant") for n in (19, 5, 3)]
    add("V-E", "larger quadrant-error increase for 68--78\\%", "68", min(q), "rows, % quadrant RANF > FSP-AE, min over N<=19")
    add("V-E", "larger quadrant-error increase for 68--78\\%", "78", max(q), "the same, max")

    # thresholds (thresholds_summary.csv, thresholds_by_order.csv, thresholds_subject.csv)
    ref = thr[thr.method == "Measured"].iloc[0]
    for k, p in (("H_az0_el0", "1.69"), ("H_az45_el0", "3.06"), ("H_az90_el0", "6.83")):
        add("V-F", "horizontal thresholds of \\(1.69^\\circ\\), \\(3.06^\\circ\\), and \\(6.83^\\circ\\)", p, ref[k], f"thresholds_summary.csv Measured {k}")
    add("V-F", "vertical thresholds of \\(4.47^\\circ\\) in front", "4.47", ref.V_az0_el0, "thresholds_summary.csv Measured V(0,0)")
    add("V-F", "and \\(5.99^\\circ\\) at \\(45^\\circ\\) elevation", "5.99", ref.V_az0_el45, "thresholds_summary.csv Measured V(0,45)")
    add("V-F", "and \\(2.73^\\circ\\) (interquartile range", "2.73", ref.D60_az0_el0, "thresholds_summary.csv Measured D(0,0)")
    ts = csv_("thresholds_subject.csv")
    dq = ts[ts.method == "Measured"].D60_az0_el0.quantile([0.25, 0.75]).to_numpy()
    add("V-F", "(interquartile range \\(2.52\\)--\\(2.95^\\circ\\) across subjects)", "2.52", dq[0], "thresholds_subject.csv Measured D(0,0), 25th percentile")
    add("V-F", "(interquartile range \\(2.52\\)--\\(2.95^\\circ\\) across subjects)", "2.95", dq[1], "the same, 75th percentile")
    ot = csv_("order_sensitivity_thresholds.csv").set_index("order")
    for o, p in ((4, "8.0"), (6, "6.8"), (11, "4.1")):
        add("V-F", "horizontal at $90^\\circ$: $8.0^\\circ$, $6.8^\\circ$, and $4.1^\\circ$", p, ot.loc[o, "az90_horizontal"], f"order_sensitivity_thresholds.csv order {o} H(90,0)")
    add("V-F", "the order-6 frontal vertical threshold is \\(8.49^\\circ\\)", "8.49", order.loc[(2.62, 6), "V_az0_el0"], "thresholds_by_order.csv 2.62 dB order 6 V(0,0)")
    add("V-F", "With \\(\\sigma_{\\mathrm{mon}}=2.62\\)~dB, the order-6", "2.62", pge["sigma_spectral_db"]["median"], "pge_population_fits.summary.json median")
    for o, p in ((4, "6.0"), (6, "4.5"), (11, "2.4")):
        add("V-F", "(frontal vertical: $6.0^\\circ$, $4.5^\\circ$, and $2.4^\\circ$", p, ot.loc[o, "az0_vertical"], f"order_sensitivity_thresholds.csv order {o} V(0,0)")
    add("V-F", "decrease with order up to order 11 without converging", "11", ot.index.max(), "order_sensitivity_thresholds.csv highest order")
    add("V-F", "the frontal horizontal threshold is stable ($1.5$--$1.7^\\circ$)", "1.5", ot.az0_horizontal.min(), "order_sensitivity_thresholds.csv H(0,0), min over orders 4-11")
    add("V-F", "the frontal horizontal threshold is stable ($1.5$--$1.7^\\circ$)", "1.7", ot.az0_horizontal.max(), "the same, max")
    fl = csv_("cue_fields/roughness_floor.csv").set_index(["cue", "axis"]).loc[("PGE", "azimuth")]
    t = "it fits the PGE \\(d'^2\\) with a median rms residual in \\(\\ln d'^2\\) of 0.26, against 0.07 for a power law"
    add("V-F", t, "0.26", fl.rms_log_resid_smooth_floor_median, "roughness_floor.csv PGE azimuth, smooth + floor")
    add("V-F", t, "0.07", fl.rms_log_resid_power_median, "roughness_floor.csv PGE azimuth, power law")
    add("V-F", "over azimuthal separations of 5--$40^\\circ$", "40", int(fl.separations_deg.split("-")[1]), "roughness_floor.csv separations_deg")
    add("V-F", "a power law plus a constant fits best with the constant at zero", "1", float(fl.power_floor_c_over_dprime2_5deg_median < 1e-6),
        f"roughness_floor.csv, median constant {fl.power_floor_c_over_dprime2_5deg_median:.1e} of d'^2 at 5 deg")
    add("V-F", "grows approximately as $\\delta^{1.0}$", "1.0", rough.loc[("PGE", "azimuth"), "dprime2_exponent_median"], "roughness_summary.csv PGE azimuth exponent")
    add("V-F", "and $\\delta^{0.6}$ with elevational separation", "0.6", rough.loc[("PGE", "elevation"), "dprime2_exponent_median"], "roughness_summary.csv PGE elevation exponent")
    rc = (ROOT / "scripts" / "cue_fields" / "cue_roughness.py").read_text()
    fit = ast.literal_eval(re.search(r"^FIT = (\{.*\})$", rc, re.M).group(1))
    add("V-F", "with azimuthal separation $\\delta$ (5--$20^\\circ$)", "5", min(fit["azimuth"]), "cue_roughness.py FIT, azimuth")
    add("V-F", "with azimuthal separation $\\delta$ (5--$20^\\circ$)", "20", max(fit["azimuth"]), "the same")
    add("V-F", "with elevational separation (10--$30^\\circ$)", "10", min(fit["elevation"]), "cue_roughness.py FIT, elevation")
    add("V-F", "with elevational separation (10--$30^\\circ$)", "30", max(fit["elevation"]), "the same")
    for cue in ("ILD", "ITD"):
        add("V-F", "as expected for a differentiable field and as observed for ILD and ITD in azimuth", "2", rough.loc[(cue, "azimuth"), "dprime2_exponent_median"], f"roughness_summary.csv {cue} azimuth exponent")

    def err(m, n):
        row = thr[(thr.method == m) & (thr.N == n)].iloc[0]
        cols = ["H_az0_el0", "H_az45_el0", "H_az90_el0", "V_az0_el0", "V_az0_el45", "D60_az0_el0"]
        return 100 * (np.exp(np.mean([abs(np.log(row[k] / ref[k])) for k in cols])) - 1)
    for n, pr, pf, ph, sup in ((19, "3", "12", "24", ("13", "19")), (5, "7", "29", "28", ("16", "18"))):
        t = "changes the six thresholds by 3\\% on average" if n == 19 else "the corresponding values are 7\\%, 29\\%, 28\\%, and 16--18\\%"
        add("V-F", t, pr, err("RANF", n), f"thresholds_summary.csv, mean |log ratio| to Measured, RANF N={n}")
        add("V-F", "compared with 12\\% for FSP-AE" if n == 19 else t, pf, err("FSP_AE", n), f"the same, FSP-AE N={n}")
        add("V-F", "24\\% for HRIR-Former" if n == 19 else t, ph, err(HF, n), f"the same, HRIR-Former N={n}")
        sv = [err(m, n) for m in (SH, MCA, NN, BARY) if ((thr.method == m) & (thr.N == n)).any()]
        tt = "13--19\\% for the SUpDEq configurations" if n == 19 else t
        add("V-F", tt, sup[0], min(sv), f"the same, SUpDEq configurations N={n}, min")
        add("V-F", tt, sup[1], max(sv), f"the same, max")
    for m, p in ((SH, "3.9"), (MCA, "5.2")):
        add("V-F", "(\\(3.9^\\circ\\) and \\(5.2^\\circ\\) at \\(N=19\\), against \\(6.0^\\circ\\))", p,
            thr[(thr.method == m) & (thr.N == 19)].V_az0_el45.iloc[0], f"thresholds_summary.csv V(0,45), {m} N=19")
    add("V-F", "(\\(3.9^\\circ\\) and \\(5.2^\\circ\\) at \\(N=19\\), against \\(6.0^\\circ\\))", "6.0", ref.V_az0_el45, "thresholds_summary.csv Measured V(0,45)")
    t = "(\\(1.22^\\circ\\) and \\(1.12^\\circ\\) at \\(N=19\\) and \\(N=5\\), against \\(1.69^\\circ\\))"
    for n, p in ((19, "1.22"), (5, "1.12")):
        add("V-F", t, p, thr[(thr.method == HF) & (thr.N == n)].H_az0_el0.iloc[0], f"thresholds_summary.csv H(0,0), HRIR-Former N={n}")
    add("V-F", t, "1.69", ref.H_az0_el0, "thresholds_summary.csv Measured H(0,0)")

    # response covariance against the bound (response_covariance_shape.json)
    rs = json.loads((AN / "response_covariance_shape.json").read_text())
    t = "Over the 41 subjects and 96 directions (24 azimuths"
    add("IV", t, "41", rs["subjects"], "response_covariance_shape.json subjects")
    add("IV", t, "96", rs["directions"], "response_covariance_shape.json directions")
    add("IV", "close to circular (median axis ratio 1.10)", "1.10", rs["response_axis_ratio_median"], "response_covariance_shape.json response_axis_ratio_median")
    add("IV", "are elongated (median 2.05)", "2.05", rs["bound_axis_ratio_median"], "response_covariance_shape.json bound_axis_ratio_median")
    add("IV", "also give near-circular responses (median axis ratio 1.08)", "1.08",
        rs["same_cue_observer"]["response_axis_ratio"]["median"], "response_covariance_shape.json same_cue_observer response_axis_ratio median")
    t = "(axis ratio above 1.2, 11\\% of cases)"
    add("IV", t, "1.2", rs["elongated_threshold"], "response_covariance_shape.json elongated_threshold")
    add("IV", t, "11", 100 * rs["fraction_response_elongated"], "response_covariance_shape.json fraction_response_elongated")
    add("IV", "their major axis lies a median \\(12^\\circ\\) from that of the bound", "12", rs["major_axis_angle_deg_median_where_elongated"], "response_covariance_shape.json major_axis_angle_deg_median_where_elongated")
    shown = thr[thr.N.isin([0, 19, 5])]
    mx = shown[[c for c in thr.columns if c[:2] in ("H_", "V_", "D6")]].to_numpy().max()
    add("IV", "is larger than every predicted threshold", "1", float(mx < 14), f"thresholds_summary.csv rows of the threshold table, largest {mx:.2f} deg < sigma_motor 14 deg")

    # discussion: aliasing, template-matched observer, observer errors, calibration, boundary ring
    energy["r"] = energy.trace_sparse_fit / energy.trace_reference_order6
    for n, p in ((19, "1.4"), (100, "1.6")):
        add("VI", "(median factors 1.4 and 1.6)", p, energy[energy.N == n].r.median(), f"sparse_fit_energy.csv sparse / dense order-6 trace, N={n}, median")
    add("VI", "raised the mean Fisher trace over the sphere above that of the dense order-6 fit for every subject", "1",
        float((energy[energy.N.isin([19, 100])].r > 1).all()), "sparse_fit_energy.csv, ratio > 1 for every subject at N=19, 100")
    add("VI", "whereas truncating the dense fit to the same order cannot raise it", "1",
        float((energy.trace_truncated_reference <= energy.trace_reference_order6 * (1 + 1e-12)).all()), "sparse_fit_energy.csv, truncated trace <= dense trace")
    sp = tm.spectral_frac_gain_to_loss.dropna()
    add("VI", "turns 80--100\\% of the predicted spectral gains", "80", 100 * sp.min(), "template_matched_summary.csv spectral_frac_gain_to_loss, min")
    add("VI", "turns 80--100\\% of the predicted spectral gains", "100", 100 * sp.max(), "the same, max")
    ia = tm[tm.index.get_level_values("N") >= 5].interaural_frac_gain_to_loss
    add("VI", "(4--27\\% become losses at \\(N\\ge5\\))", "4", 100 * ia.min(), "template_matched_summary.csv interaural_frac_gain_to_loss, N>=5, min")
    add("VI", "(4--27\\% become losses at \\(N\\ge5\\))", "27", 100 * ia.max(), "the same, max")
    s19 = tm.loc[[(SH, 19), (MCA, 19)]]
    add("VI", "61--77\\% of all predicted gains", "61", 100 * s19.frac_gain_to_loss.min(), "template_matched_summary.csv frac_gain_to_loss, SH and MCA N=19, min")
    add("VI", "61--77\\% of all predicted gains", "77", 100 * s19.frac_gain_to_loss.max(), "the same, max")
    add("VI", "(median ratio to the reference 0.74--0.89)", "0.74", s19.median_template_ratio_where_gain.min(), "median_template_ratio_where_gain, SH and MCA N=19, min")
    add("VI", "(median ratio to the reference 0.74--0.89)", "0.89", s19.median_template_ratio_where_gain.max(), "the same, max")
    for m in (SH, MCA):
        add("VI", "about 6\\% reverse sign", "6", 100 * tm.loc[(m, 19), "frac_gain_to_reversal"], f"frac_gain_to_reversal, {m} N=19")
    add("VI", "against 46\\% (median 0.99) for RANF", "46", 100 * tm.loc[("RANF", 19), "frac_gain_to_loss"], "frac_gain_to_loss, RANF N=19")
    add("VI", "against 46\\% (median 0.99) for RANF", "0.99", tm.loc[("RANF", 19), "median_template_ratio_where_gain"], "median_template_ratio_where_gain, RANF N=19")
    sa = cell.loc[[(m, n) for m in (SH, MCA) for n in (100, 19)]]
    add("VI", "increased local polar error (1.9--14.8", "1.9", sa["Relative local polar RMS"].min(), "cell_summary.csv local polar, SH and MCA N=100, 19, min")
    add("VI", "increased local polar error (1.9--14.8", "14.8", sa["Relative local polar RMS"].max(), "the same, max")
    add("VI", "and quadrant error (4--47~pp)", "4", sa["Relative quadrant error"].min(), "cell_summary.csv quadrant, SH and MCA N=100, 19, min")
    add("VI", "and quadrant error (4--47~pp)", "47", sa["Relative quadrant error"].max(), "the same, max")
    st = pge["sigma_spectral_db"]
    add("VI", "all 34 participants of the SONICOM Multi-Experiment Auditory Localisation Dataset", "34", pge["participants_successful"], "pge_population_fits.summary.json participants_successful")
    add("VI", "median effective spectral noise of 2.62~dB (interquartile range 2.14--3.10~dB)", "2.62", st["median"], "pge_population_fits.summary.json median")
    add("VI", "median effective spectral noise of 2.62~dB (interquartile range 2.14--3.10~dB)", "2.14", st["iqr"][0], "the same, 25th percentile")
    add("VI", "median effective spectral noise of 2.62~dB (interquartile range 2.14--3.10~dB)", "3.10", st["iqr"][1], "the same, 75th percentile")
    band = re.search(r"^BAND = \(([\d.]+), ([\d.]+)\)$", (ROOT / "scripts" / "pge_calibration" / "pge.py").read_text(), re.M)
    add("VI", "with PGE features over 0.7--16~kHz", "0.7", float(band.group(1)) / 1000, "pge.py BAND, kHz")
    add("VI", "with PGE features over 0.7--16~kHz", "16", float(band.group(2)) / 1000, "the same")
    sys.path.insert(0, str(ROOT / "scripts"))
    import fisher_lib
    add("VI", "uses the generic 1.25~dB spectral noise", "1.25", fisher_lib.SIGMA["mon"], "fisher_lib.SIGMA, primary sigma_mon")
    add("VI", "are correlated (\\(r=-0.53\\))", "-0.53", pge["sigma_spectral_vs_prior"]["pearson_r"], "pge_population_fits.summary.json, Pearson r spectral vs prior")
    add("VI", "from \\(4.5^\\circ\\) to \\(8.5^\\circ\\) vertically in front", "4.5", order.loc[(1.25, 6), "V_az0_el0"], "thresholds_by_order.csv 1.25 dB order 6 V(0,0)")
    add("VI", "from \\(4.5^\\circ\\) to \\(8.5^\\circ\\) vertically in front", "8.5", order.loc[(2.62, 6), "V_az0_el0"], "thresholds_by_order.csv 2.62 dB order 6 V(0,0)")
    add("VI", "from \\(6.8^\\circ\\) to \\(10.6^\\circ\\) horizontally at \\(90^\\circ\\) azimuth", "6.8", order.loc[(1.25, 6), "H_az90_el0"], "thresholds_by_order.csv 1.25 dB order 6 H(90,0)")
    add("VI", "from \\(6.8^\\circ\\) to \\(10.6^\\circ\\) horizontally at \\(90^\\circ\\) azimuth", "10.6", order.loc[(2.62, 6), "H_az90_el0"], "thresholds_by_order.csv 2.62 dB order 6 H(90,0)")
    cvs = json.loads((AN / "sh_cross_validation.json").read_text())
    med = {int(k): v for k, v in cvs["median_rms_dprime"].items()}
    t = "the order-6 fit predicts held-out cue vectors with a median rms \\(d'\\) of 2.67 (PGE 2.54, ITD 0.48, ILD 0.62)"
    add("VI", "over the measured directions of the 34 heads", "34", cvs["heads"], "sh_cross_validation.json heads")
    for k, p in (("rms_dprime_all", "2.67"), ("rms_dprime_pge", "2.54"), ("rms_dprime_itd", "0.48"), ("rms_dprime_ild", "0.62")):
        add("VI", t, p, med[6][k], f"sh_cross_validation.json order 6 {k}")
    best = min(med, key=lambda o: med[o]["rms_dprime_all"])
    add("VI", "against 1.91 at order 15, the lowest of the orders tested (2--20)", "1.91", med[best]["rms_dprime_all"], "sh_cross_validation.json minimum over orders")
    add("VI", "against 1.91 at order 15, the lowest of the orders tested (2--20)", "15", best, "sh_cross_validation.json order of the minimum")
    add("VI", "the lowest of the orders tested (2--20)", "2", min(med), "sh_cross_validation.json lowest order tested")
    add("VI", "the lowest of the orders tested (2--20)", "20", max(med), "sh_cross_validation.json highest order tested")
    ident = json.loads((AN / "cue_fields" / "order_identifiability.json").read_text())
    t = "the fitted cue difference departs from the measured one by a median \\(d'\\) of 1.92 at order 4 and 1.79 at order 11, against a median measured difference of 2.69"
    add("VI", t, "1.92", ident["orders"]["4"]["neighbour_difference_cv_error_dprime_median"], "order_identifiability.json order 4")
    add("VI", t, "1.79", ident["orders"]["11"]["neighbour_difference_cv_error_dprime_median"], "order_identifiability.json order 11")
    add("VI", t, "2.69", ident["neighbour_difference_measured_dprime_median"], "order_identifiability.json measured")
    add("VI", "(median separation \\(4.3^\\circ\\))", "4.3", ident["neighbour_spacing_deg_median"], "order_identifiability.json neighbour spacing")
    add("VI", "above order 11 the gradients of the fit are not determined", "11", max(int(L) for L, v in ident["orders"].items() if v["rank"] == v["n_coefficients"]), "order_identifiability.json highest full-rank order")
    add("VI", "extends the comparison only to order 11", "11", max(orders), "order_sensitivity_cells.csv highest order")
    ch = (bound.airm_excl_m45 / bound.airm_all - 1).abs()
    add("VI", "changes mean AIRM by at most 9\\%", "9", 100 * ch.max(), "boundary_sensitivity_cells.csv, max |excluding -45 deg / all - 1|")
    changed = {n: (bound[bound.N == n].sort_values("airm_all").method.tolist(),
                   bound[bound.N == n].sort_values("airm_excl_m45").method.tolist()) for n in bound.N.unique()}
    changed = {n: (a, b) for n, (a, b) in changed.items() if a != b}
    one = list(changed) == [19] and [m for m, k in zip(*changed[19]) if m != k] == [HF, NN]
    add("VI", "and the ranking only at \\(N=19\\), where SUpDEq-Natural-MCA and HRIR-Former change places", "1", float(one),
        "boundary_sensitivity_cells.csv, ranking by mean AIRM changes only at N=19, by HRIR-Former and Natural swapping")
    rk = s.set_index(["N", "variant"]).ranking
    prim, mon = "primary (SH 6, sigma_mon 1.25 dB)", "sigma_mon 2.62 dB"
    t = "It leaves the order-6 method ranking unchanged at \\(N=19\\) and \\(N=5\\); at \\(N=3\\), FSP-AE and HRIR-Former change places"
    flip = lambda r: r.split(" < ")
    a3, b3 = flip(rk[(3, prim)]), flip(rk[(3, mon)])
    ok = rk[(19, prim)] == rk[(19, mon)] and rk[(5, prim)] == rk[(5, mon)] and \
        [m for m, k in zip(a3, b3) if m != k] == [HF, "FSP_AE"]
    add("VI", t, "1", float(ok), "sensitivity_rankings.csv, primary vs sigma_mon 2.62 dB rankings at N=19, 5, 3")
    loss = 100 * (1 - signed.loc["FSP_AE"].fracMoreInfo)
    add("VI", "FSP-AE shows at 71--96\\% of directions", "71", loss.min(), "signed_scale.csv 1 - fracMoreInfo, FSP-AE, min over N")
    add("VI", "FSP-AE shows at 71--96\\% of directions", "96", loss.max(), "the same, max")
    hfdir = ROOT / "ml_comparator_research" / "hrir_former"
    hp = re.search(r"^LR, BETAS, WEIGHT_DECAY, EPOCHS, BATCH = ([^,]+), \(([^)]+)\), ([^,]+), (\d+), (\d+)$",
                   (hfdir / "train_hrir_former.py").read_text(), re.M)
    add("IV-B", "learning rate \\(3\\times10^{-4}\\)", "3e-4", float(hp.group(1)), "train_hrir_former.py LR")
    add("IV-B", "weight decay 0.01)", "0.01", float(hp.group(3)), "train_hrir_former.py WEIGHT_DECAY")
    add("IV-B", "batch size (8)", "8", int(hp.group(5)), "train_hrir_former.py BATCH")
    add("IV-B", "number of epochs (500)", "500", int(hp.group(4)), "train_hrir_former.py EPOCHS")
    proto = json.loads((ROOT / "ml_comparator_research" / "comparator_protocol" / "outputs" / "hu_hrtfformer_protocol.json").read_text())
    add("IV-B", "on the 162 training subjects", "162", len(proto["trainSubjectIds"]), "hu_hrtfformer_protocol.json trainSubjectIds")
    rc = json.loads((hfdir / "results" / "reproduction_comparison.json").read_text())
    rel, rep_ = rc["released"]["held_out_by_training_split"], rc["reproduced"]["held_out_by_training_split"]
    add("IV-B", "retrained with 19 known directions", "19", rc["num_known"], "reproduction_comparison.json num_known")
    add("IV-B", "on the 19 subjects that this split holds out", "19", rel["num_subjects"], "reproduction_comparison.json num_subjects")
    for key, text, pr, pl in (("nmse_db", "normalised mean-square error \\(-5.90\\) against \\(-6.13\\)~dB", "-5.90", "-6.13"),
                              ("cosine_distance", "cosine distance 0.272 against 0.256", "0.272", "0.256"),
                              ("itd_error_us", "ITD error 22.0 against 23.7~\\textmu s", "22.0", "23.7"),
                              ("ild_error_db", "ILD error 1.18 against 1.23~dB", "1.18", "1.23")):
        add("IV-B", text, pr, rep_[key], f"reproduction_comparison.json reproduced {key}")
        add("IV-B", text, pl, rel[key], f"reproduction_comparison.json released {key}")
    return E


def tables_match():
    """Regenerate the four tables into a temporary folder and compare them with paper/tables."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import write_tables as W
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        W.TABLES = Path(tmp)
        W.main()
        for f in sorted(Path(tmp).glob("*.tex")):
            out.append((f.name, f.read_text(encoding="utf-8") == (ROOT / "paper" / "tables" / f.name).read_text(encoding="utf-8")))
    return out


def rounds_to(value, printed):
    if not np.isfinite(value):
        return False
    q = Decimal(printed)
    return Decimal(repr(float(value))).quantize(q, rounding=ROUND_HALF_UP) == q


def main(tex_path, out):
    tex = re.sub(r"\s+", " ", Path(tex_path).read_text(encoding="utf-8"))
    rows, fails = [], []
    for loc, text, printed, value, src in entries():
        found = re.sub(r"\s+", " ", text) in tex
        ok = found and rounds_to(value, printed)
        rows.append({"location": loc, "text": text, "printed": printed, "stored": f"{value:.6g}", "source": src,
                     "in_paper": found, "rounds_to_printed": ok})
        if not ok:
            fails.append(rows[-1])
    for name, same in tables_match():
        rows.append({"location": "table", "text": name, "printed": "", "stored": "", "source": "write_tables.py",
                     "in_paper": True, "rounds_to_printed": same})
        if not same:
            fails.append(rows[-1])
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} entries, {len(fails)} fail")
    for r in fails:
        print(r)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex", default=str(ROOT / "paper" / "Fisher_Rao_HRTF_Evaluation.tex"))
    ap.add_argument("--out", default=str(ROOT / "results" / "paper_numbers.csv"))
    a = ap.parse_args()
    main(a.tex, a.out)
