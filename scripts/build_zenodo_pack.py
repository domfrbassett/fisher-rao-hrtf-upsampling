"""Assemble the Zenodo archive of the Fisher tensor files.

metric_tensors.zip   metric_tensors/subject_####/: per subject, the reference and HRIR-Former from the
                     HRIR-Former "method" runs and the six original methods from the "orders" runs. Every file
                     holds the per-cue-family Gram matrices at SH orders 4 to 11, and every reconstruction file
                     the cross terms. Unzipped into results/evaluation/, it serves every analysis that reads
                     results/evaluation, including the template-matched observer and the order sensitivity.
SHA256SUMS.txt       a checksum for every tensor file, paths relative to results/.

Where several runs hold a file, the last run in name order is used, as in merge_worker_runs. Each subject must
have every evaluated row, and every file must hold orders 4 to 11 and a tensor equal to that of the file in
results/evaluation/metric_tensors/ behind the summary CSV. For the reference and the six original methods, the
Gram matrices and cross terms at SH orders 4, 6 and 8 must equal those of the "tensors" runs.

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


def rel(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.nanmax(np.abs(a - b)) / np.nanmax(np.abs(b)))


def main(out: Path):
    rows = pd.read_csv(RESULTS / "evaluation" / "full_evaluation_summary.csv")
    rows = rows[rows.status == "completed"]
    expected = {(int(r.subjectId), f"{r.method}_N{int(r.retainedDirections):03d}_metric_tensor.mat") for r in rows.itertuples()}
    subjects = sorted(rows.subjectId.unique().astype(int))

    tensors = latest_files("evaluation_tensors_w*")
    hf = latest_files("evaluation_hf_w*")
    orders = latest_files("evaluation_orders_w*")

    pack = {(sid, "reference_metric_tensor.mat"): hf[(sid, "reference_metric_tensor.mat")] for sid in subjects}
    for sid, name in expected:
        pack[(sid, name)] = (hf if name.startswith("HRIR_Former_") else orders)[(sid, name)]

    worst_tensor = worst_tensors_run = 0.0
    for (sid, name), p in sorted(pack.items()):
        rec = F.read_tensor_file(p, all_orders=True)
        assert rec["orders"] == tuple(range(4, 12)), f"orders: {p}"
        if name != "reference_metric_tensor.mat":
            assert "cross" in rec, f"no cross terms: {p}"
        used = F.read_tensor_file(RESULTS / "evaluation" / "metric_tensors" / f"subject_{sid:04d}" / name)
        worst_tensor = max(worst_tensor, rel(rec["tensor"], used["tensor"]))
        if name.startswith("HRIR_Former_"):
            continue
        a, b = F.read_tensor_file(p), F.read_tensor_file(tensors[(sid, name)])
        worst_tensors_run = max(worst_tensors_run, rel(a["gram"], b["gram"]))
        if "cross" in b:
            worst_tensors_run = max(worst_tensors_run, rel(a["cross"], b["cross"]))
    print(f"{len(subjects)} subjects, {len(pack)} files; largest relative difference: tensors from "
          f"results/evaluation {worst_tensor:.1e}, Gram matrices and cross terms from the tensors runs "
          f"{worst_tensors_run:.1e}")

    out.mkdir(parents=True, exist_ok=True)
    sums = []
    with zipfile.ZipFile(out / "metric_tensors.zip", "w", zipfile.ZIP_STORED) as z:
        for (sid, name), p in sorted(pack.items()):
            arc = f"metric_tensors/subject_{sid:04d}/{name}"
            z.write(p, arc)
            sums.append(f"{sha256(p)}  evaluation/{arc}")
    print(f"metric_tensors.zip: {(out / 'metric_tensors.zip').stat().st_size / 1e9:.2f} GB")
    (out / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=REPO / "zenodo_pack")
    main(ap.parse_args().out)
