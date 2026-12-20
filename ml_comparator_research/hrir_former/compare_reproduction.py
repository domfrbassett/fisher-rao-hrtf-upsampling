"""Compare a reproduced HRIR-Former checkpoint with the released one on the authors' data.

Both are evaluated with the authors' metrics (NMSE, cosine distance, ITD and ILD error), with the measured
directions kept as in their test script, on two subject sets of their data file: the subjects their training
split holds out (shuffled with seed 42) and the subjects their test script uses (unshuffled).
Usage: python compare_reproduction.py --repo <HRIR-Former checkout> --mat <their .mat> --num-known 19
           --released <checkpoint_19.pth> --reproduced <checkpoint_19.pth> --out <json>
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import torch
from torch.utils.data import DataLoader


def evaluate(model, dataset, collate_fn, metrics, device):
    nmse_db, cosine_distance, itd_diff, ild_diff = metrics
    out = {"nmse_db": [], "cosine_distance": [], "itd_error_us": [], "ild_error_db": []}
    with torch.no_grad():
        for batch in DataLoader(dataset, batch_size=4, shuffle=False, collate_fn=collate_fn):
            pred = model(batch["H_norm"].to(device), batch["mask"].to(device), batch["geo_feat"].to(device),
                         fuse=True, return_cues=False).cpu().numpy()
            gt, masks, norms = batch["H_gt"].numpy(), batch["mask"].numpy(), batch["norm"].numpy()
            pred = pred * (1.0 - masks[..., None]) + gt * masks[..., None]
            for b in range(len(batch["path"])):
                g, p = gt[b] * norms[b], pred[b] * norms[b]
                out["nmse_db"].append(float(nmse_db(g, p, masks[b])))
                out["cosine_distance"].append(float(cosine_distance(g, p, masks[b])))
                t = g.shape[-1] // 2
                g2, p2 = g.reshape(g.shape[0], 2, t), p.reshape(p.shape[0], 2, t)
                out["itd_error_us"].append(float(itd_diff(g2, p2, fs=48000)))
                out["ild_error_db"].append(float(ild_diff(g2, p2)))
    return {k: float(np.mean(v)) for k, v in out.items()} | {"num_subjects": len(dataset)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True, type=Path)
    ap.add_argument("--mat", required=True, type=Path)
    ap.add_argument("--num-known", required=True, type=int)
    ap.add_argument("--released", required=True, type=Path)
    ap.add_argument("--reproduced", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    a = ap.parse_args()
    sys.path.insert(0, str(a.repo))
    from dataloader import HRTFDataset, collate_fn
    from metric import calculate_ild_difference, calculate_itd_difference, cosine_distance, nmse_db
    from model_joint import InpaintNet

    metrics = (nmse_db, cosine_distance, calculate_itd_difference, calculate_ild_difference)
    sets = {name: HRTFDataset(str(a.mat), split="val", mask_ratio=0.0, num_known=a.num_known, split_mode="sonicom",
                              shuffle_subjects=shuffle)
            for name, shuffle in (("held_out_by_training_split", True), ("test_script_split", False))}
    k = sets["held_out_by_training_split"][0]["H_norm"].shape[1]
    result = {"mat": str(a.mat), "num_known": a.num_known}
    for label, path in (("released", a.released), ("reproduced", a.reproduced)):
        model = InpaintNet(K=k).to(a.device)
        model.load_state_dict(torch.load(path, map_location=a.device, weights_only=False)["model_state_dict"])
        model.eval()
        result[label] = {name: evaluate(model, ds, collate_fn, metrics, a.device) for name, ds in sets.items()}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=1))
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
