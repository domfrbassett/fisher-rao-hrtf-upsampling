"""Write the shared-protocol SONICOM subjects as one MAT file for HRIR-Former training and export.

Fields: HRIR_L_meas, HRIR_R_meas (directions x samples x subjects), POS_meas (directions x 3 x subjects,
Cartesian unit vectors), subject_ids, train_subject_ids, test_subject_ids, retained_<N> (zero-based
direction indices of the shared masks).
Usage: python prepare_hrir_former_data.py --sofa-root <SONICOM_ROOT> [--protocol <json>] [--out <mat>]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import sofar as sf
from scipy.io import savemat

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE.parent / "comparator_protocol" / "outputs" / "hu_hrtfformer_protocol.json"


def find_sofa(root, pattern, sid):
    name = pattern.replace("P*", f"P{sid:04d}")
    matches = list(Path(root).rglob(name))
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected one {name} below {root}; found {len(matches)}")
    return matches[0]


def unit_vectors(source_position_deg):
    az, el = np.radians(source_position_deg[:, 0]), np.radians(source_position_deg[:, 1])
    return np.stack([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)], axis=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sofa-root", required=True, type=Path)
    ap.add_argument("--protocol", type=Path, default=PROTOCOL)
    ap.add_argument("--out", type=Path, default=HERE / "work" / "sonicom_protocol.mat")
    a = ap.parse_args()
    proto = json.loads(a.protocol.read_text())
    train = list(proto["trainSubjectIds"])
    test = list(proto["testSubjectIds"])
    ids = sorted(train + test)
    hl, hr, pos, grid = [], [], [], None
    for sid in ids:
        sofa = sf.read_sofa(str(find_sofa(a.sofa_root, proto["sofaPattern"], sid)), verbose=False)
        sp = np.asarray(sofa.SourcePosition, dtype=float)
        if grid is None:
            grid = sp
        elif not np.allclose(sp[:, :2], grid[:, :2]):
            raise ValueError(f"P{sid:04d} has a different direction grid")
        ir = np.asarray(sofa.Data_IR, dtype=np.float32)
        hl.append(ir[:, 0, :])
        hr.append(ir[:, 1, :])
        pos.append(unit_vectors(sp).astype(np.float32))
    out = {"HRIR_L_meas": np.stack(hl, -1), "HRIR_R_meas": np.stack(hr, -1), "POS_meas": np.stack(pos, -1),
           "subject_ids": np.array(ids), "train_subject_ids": np.array(train), "test_subject_ids": np.array(test)}
    for n, idx in proto["sonicomDirectionIndices"].items():
        out[f"retained_{int(n)}"] = np.array(idx)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    savemat(a.out, out, do_compression=False)
    print(f"{len(train)} training and {len(test)} test subjects -> {a.out}")


if __name__ == "__main__":
    main()
