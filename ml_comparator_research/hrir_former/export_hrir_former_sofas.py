"""Write HRIR-Former reconstructions of the test subjects as SOFA files for the MATLAB evaluation.

Every direction holds the model output; retained directions are not replaced by the measurements.
Output: <out-root>/HRIR_Former/N###/Sonicom_<id>.sofa, with the subject's measured SOFA file as template.
Usage: python export_hrir_former_sofas.py --repo <HRIR-Former checkout> --mat work/sonicom_protocol.mat
           --ckpt-dir <dir with checkpoint_<N>.pth> --sofa-root <SONICOM_ROOT> --out-root ml_sofas_without_node_replacement
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import sofar as sf
import torch

from prepare_hrir_former_data import find_sofa
from train_hrir_former import ProtocolDataset, protocol_subjects

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE.parent / "comparator_protocol" / "outputs" / "hu_hrtfformer_protocol.json"
RETENTIONS = (3, 5, 19, 100)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True, type=Path)
    ap.add_argument("--mat", required=True, type=Path)
    ap.add_argument("--ckpt-dir", required=True, type=Path)
    ap.add_argument("--sofa-root", required=True, type=Path)
    ap.add_argument("--out-root", required=True, type=Path)
    ap.add_argument("--protocol", type=Path, default=PROTOCOL)
    ap.add_argument("--retentions", type=int, nargs="+", default=list(RETENTIONS))
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    a = ap.parse_args()
    sys.path.insert(0, str(a.repo))
    from model_joint import InpaintNet

    pattern = json.loads(a.protocol.read_text())["sofaPattern"]
    test = protocol_subjects(a.mat, "test")
    for n in a.retentions:
        ds = ProtocolDataset(a.mat, test, n)
        state = torch.load(a.ckpt_dir / f"checkpoint_{n}.pth", map_location=a.device, weights_only=False)
        model = InpaintNet(K=ds[0]["H_norm"].shape[1]).to(a.device)
        model.load_state_dict(state["model_state_dict"])
        model.eval()
        dest = a.out_root / "HRIR_Former" / f"N{n:03d}"
        dest.mkdir(parents=True, exist_ok=True)
        with torch.no_grad():
            for i, sid in enumerate(test):
                item = ds[i]
                pred = model(item["H_norm"][None].to(a.device), item["mask"][None].to(a.device),
                             item["geo_feat"][None].to(a.device), fuse=True, return_cues=False)[0].cpu().numpy()
                h = pred * float(item["norm"])
                ns = h.shape[1] // 2
                sofa = sf.read_sofa(str(find_sofa(a.sofa_root, pattern, sid)), verbose=False)
                sofa.Data_IR = np.stack([h[:, :ns], h[:, ns:]], axis=1).astype(np.float64)
                sf.write_sofa(str(dest / f"Sonicom_{sid}.sofa"), sofa)
        print(f"N={n}: {len(test)} subjects -> {dest}", flush=True)


if __name__ == "__main__":
    main()
