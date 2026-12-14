"""Train HRIR-Former (Xu et al., Interspeech 2026) with the released model and loss.

Settings read from the released checkpoints: AdamW, learning rate 3e-4 (constant), betas (0.9, 0.999),
weight decay 0.01, 500 epochs, 23 optimiser steps per epoch (batch size 8 over 179 subjects).

Modes:
  reproduce  the authors' data file, subject split and known-direction mask (their HRTFDataset), for
             comparison with their released checkpoints;
  protocol   the shared-protocol training subjects and retained directions (prepare_hrir_former_data.py),
             each subject normalised by the peak magnitude over its retained directions.
A checkpoint is written after every epoch, and training resumes from it.
Usage:
  python train_hrir_former.py reproduce --repo <HRIR-Former checkout> --mat <their .mat> --num-known 19 --out <dir>
  python train_hrir_former.py protocol --repo <HRIR-Former checkout> --mat work/sonicom_protocol.mat --num-known 19 --out <dir>
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy.io import loadmat
from torch.utils.data import DataLoader, Dataset

LR, BETAS, WEIGHT_DECAY, EPOCHS, BATCH = 3e-4, (0.9, 0.999), 0.01, 500, 8


class ProtocolDataset(Dataset):
    """Shared-protocol subjects with a fixed set of retained directions."""

    def __init__(self, mat_path, subjects, num_known):
        d = loadmat(mat_path)
        ids = list(np.ravel(d["subject_ids"]))
        cols = [ids.index(s) for s in subjects]
        self.hl = np.asarray(d["HRIR_L_meas"][:, :, cols], np.float32)
        self.hr = np.asarray(d["HRIR_R_meas"][:, :, cols], np.float32)
        self.pos = np.asarray(d["POS_meas"][:, :, cols], np.float32)
        self.subjects = list(subjects)
        self.mask = np.zeros(self.hl.shape[0], np.float32)
        self.mask[np.ravel(d[f"retained_{num_known}"]).astype(int)] = 1.0

    def __len__(self):
        return len(self.subjects)

    def __getitem__(self, i):
        h = torch.from_numpy(np.concatenate([self.hl[:, :, i], self.hr[:, :, i], ], axis=-1))
        mask = torch.from_numpy(self.mask)
        norm = torch.abs(h * mask.unsqueeze(-1)).max()
        h_norm = h / (norm + 1e-8)
        return {"H_norm": h_norm, "norm": norm, "mask": mask, "H_gt": h_norm.clone(),
                "geo_feat": torch.from_numpy(self.pos[:, :, i]), "path": f"subject_{self.subjects[i]}"}


def protocol_subjects(mat_path, which):
    return [int(s) for s in np.ravel(loadmat(mat_path, variable_names=[f"{which}_subject_ids"])[f"{which}_subject_ids"])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["reproduce", "protocol"])
    ap.add_argument("--repo", required=True, type=Path)
    ap.add_argument("--mat", required=True, type=Path)
    ap.add_argument("--num-known", required=True, type=int)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--epochs", type=int, default=EPOCHS)
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    sys.path.insert(0, str(a.repo))
    from dataloader import HRTFDataset, collate_fn
    from loss import hrir_cue_loss
    from model_joint import InpaintNet

    if a.threads:
        torch.set_num_threads(a.threads)
    torch.manual_seed(a.seed)
    np.random.seed(a.seed)
    if a.mode == "reproduce":
        ds = HRTFDataset(str(a.mat), split="train", mask_ratio=0.0, num_known=a.num_known, split_mode="sonicom")
    else:
        ds = ProtocolDataset(a.mat, protocol_subjects(a.mat, "train"), a.num_known)
    loader = DataLoader(ds, batch_size=BATCH, shuffle=True, collate_fn=collate_fn,
                        generator=torch.Generator().manual_seed(a.seed))
    k = ds[0]["H_norm"].shape[1]
    model = InpaintNet(K=k).to(a.device)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, betas=BETAS, weight_decay=WEIGHT_DECAY)
    a.out.mkdir(parents=True, exist_ok=True)
    ckpt = a.out / f"checkpoint_{a.num_known}.pth"
    start = 0
    if ckpt.exists():
        state = torch.load(ckpt, map_location=a.device, weights_only=False)
        model.load_state_dict(state["model_state_dict"])
        opt.load_state_dict(state["optimizer_state_dict"])
        torch.set_rng_state(state["torch_rng_state"])
        loader.generator.set_state(state["loader_rng_state"])
        start = int(state["epoch"])
    log = a.out / f"log_{a.num_known}.jsonl"
    for epoch in range(start, a.epochs):
        model.train()
        t0, sums, n = time.time(), {"total": 0.0, "hrir": 0.0, "itd": 0.0, "ild": 0.0}, 0
        for batch in loader:
            h = batch["H_norm"].to(a.device)
            mask = batch["mask"].to(a.device)
            pred, itd, ild = model(h, mask, batch["geo_feat"].to(a.device), fuse=True, return_cues=True)
            loss, parts = hrir_cue_loss(pred, batch["H_gt"].to(a.device), mask, itd, ild)
            opt.zero_grad()
            loss.backward()
            opt.step()
            sums["total"] += loss.item()
            for key, v in parts.items():
                sums[key] += v
            n += 1
        torch.save({"epoch": epoch + 1, "model_state_dict": model.state_dict(), "optimizer_state_dict": opt.state_dict(),
                    "torch_rng_state": torch.get_rng_state(), "loader_rng_state": loader.generator.get_state()}, ckpt)
        with log.open("a") as f:
            f.write(json.dumps({"epoch": epoch + 1, "steps": n, "seconds": round(time.time() - t0, 2),
                                **{key: v / n for key, v in sums.items()}}) + "\n")
        print(f"epoch {epoch + 1}/{a.epochs}  loss {sums['total'] / n:.5f}  {time.time() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
