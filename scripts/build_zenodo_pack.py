"""Assemble the Zenodo archive of the Fisher tensor files.

metric_tensors.zip     metric_tensors/subject_####/: the reference, the six original methods from the "tensors"
                       runs (cross terms, SH orders 4, 6, 8) and HRIR-Former from its "method" runs (cross
                       terms, SH orders 4 to 11). Unzipped into results/evaluation/, it serves every analysis
                       that reads results/evaluation, including the template-matched observer.
order_tensors.zip      evaluation_orders/metric_tensors/subject_####/: the reference and the six original
                       methods from the "orders" runs (SH orders 4 to 11). Unzipped into results/, it serves
                       scripts/order_sensitivity.py with results/evaluation.
SHA256SUMS.txt         a checksum for every tensor file, paths relative to results/.

Where several runs hold a file, the last run in name order is used, as in merge_worker_runs. Every
reconstruction file in metric_tensors.zip must hold cross terms, its tensors must equal those of the file in
results/evaluation/metric_tensors/ behind the summary CSV, and each subject must have every evaluated row.

Usage: python scripts/build_zenodo_pack.py [--out zenodo_pack]
"""
from __future__ import annotations

import argparse
import hashlib
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

import fisher_lib as F

REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "results"


def latest_files(pattern: str) -> dict[tuple[int, str], Path]:
    files = {}
    for root in sorted(RESULTS.glob(pattern), key=lambda p: (len(p.name), p.name)):
        for d in sorted((root / "metric_tensors").glob("subject_*")):
            sid = int(d.name.split("_")[1])
            for p in sorted(d.glob("*_metric_tensor.mat")):
                files[(sid, p.name)] = p
    return files


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main(out: Path):
    rows = pd.read_csv(RESULTS / "evaluation" / "full_evaluation_summary.csv")
    rows = rows[rows.status == "completed"]
    expected = {(int(r.subjectId), f"{r.method}_N{int(r.retainedDirections):03d}_metric_tensor.mat") for r in rows.itertuples()}
    subjects = sorted(rows.subjectId.unique().astype(int))

    tensors = latest_files("evaluation_tensors_w*")
    hf = latest_files("evaluation_hf_w*")
    orders = latest_files("evaluation_orders_w*")

    main_pack, order_pack = {}, {}
    for sid in subjects:
        main_pack[(sid, "reference_metric_tensor.mat")] = hf[(sid, "reference_metric_tensor.mat")]
        order_pack[(sid, "reference_metric_tensor.mat")] = orders[(sid, "reference_metric_tensor.mat")]
    for sid, name in expected:
        src = hf if name.startswith("HRIR_Former_") else tensors
        main_pack[(sid, name)] = src[(sid, name)]
        if not name.startswith("HRIR_Former_"):
            order_pack[(sid, name)] = orders[(sid, name)]

    worst = 0.0
    for (sid, name), p in sorted(main_pack.items()):
        rec = F.read_tensor_file(p)
        if name != "reference_metric_tensor.mat":
            assert "cross" in rec, f"no cross terms: {p}"
        used = F.read_tensor_file(RESULTS / "evaluation" / "metric_tensors" / f"subject_{sid:04d}" / name)
        worst = max(worst, float(np.nanmax(np.abs(rec["tensor"] - used["tensor"]) / np.nanmax(np.abs(used["tensor"])))))
    for (sid, name), p in order_pack.items():
        assert F.read_tensor_file(p, all_orders=True)["orders"] == tuple(range(4, 12)), f"orders: {p}"
    print(f"{len(subjects)} subjects; metric_tensors {len(main_pack)} files, evaluation_orders {len(order_pack)} files; "
          f"largest relative tensor difference from results/evaluation {worst:.1e}")

    out.mkdir(parents=True, exist_ok=True)
    sums = []
    for zname, pack, prefix in (("metric_tensors.zip", main_pack, "metric_tensors"),
                                ("order_tensors.zip", order_pack, "evaluation_orders/metric_tensors")):
        with zipfile.ZipFile(out / zname, "w", zipfile.ZIP_STORED) as z:
            for (sid, name), p in sorted(pack.items()):
                arc = f"{prefix}/subject_{sid:04d}/{name}"
                z.write(p, arc)
                sums.append(f"{sha256(p)}  {'evaluation/' + arc if prefix == 'metric_tensors' else arc}")
        print(f"{zname}: {(out / zname).stat().st_size / 1e9:.2f} GB")
    (out / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=REPO / "zenodo_pack")
    main(ap.parse_args().out)
