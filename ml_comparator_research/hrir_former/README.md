# HRIR-Former comparator

Retrains HRIR-Former (Xu et al., Interspeech 2026, https://github.com/ShaoHenry/HRIR-Former) with the
released model (`model_joint.py`), loss (`loss.py`) and data loader, which are imported from a separate
checkout of that repository. The released code has no training script; the optimiser settings, epoch
count and steps per epoch are those stored in the released checkpoints (see `train_hrir_former.py`).

- `prepare_hrir_former_data.py`: shared-protocol subjects and retained-direction
  indices as one MAT file in the layout of the released loader, positions as Cartesian unit vectors.
- `train_hrir_former.py reproduce`: the authors' data file, split and known-direction mask, to compare
  with the released checkpoints.
- `train_hrir_former.py protocol`: the shared-protocol training subjects and retained directions; each
  subject is normalised by its peak magnitude over the retained directions (the released loader uses
  the peak over the missing directions).
- `compare_reproduction.py`: the authors' metrics for a reproduced and the released checkpoint on the
  subjects their training split holds out and on those their test script uses. The result for 19 known
  directions is `results/reproduction_comparison.json`.
- `export_hrir_former_sofas.py`: test-subject reconstructions at every direction, without retained-node
  replacement, as `<out-root>/HRIR_Former/N###/Sonicom_<id>.sofa`.

```powershell
python ml_comparator_research/hrir_former/train_hrir_former.py reproduce --repo <HRIR-Former checkout> --mat <HRIR-Former checkout>/data/SONICOM_aligned_withoutMinPhase.mat --num-known 19 --out ml_comparator_research/hrir_former/work/reproduce
python ml_comparator_research/hrir_former/compare_reproduction.py --repo <HRIR-Former checkout> --mat <HRIR-Former checkout>/data/SONICOM_aligned_withoutMinPhase.mat --num-known 19 --released <HRIR-Former checkout>/checkpoints_hrtf/checkpoint_19.pth --reproduced ml_comparator_research/hrir_former/work/reproduce/checkpoint_19.pth --out ml_comparator_research/hrir_former/results/reproduction_comparison.json
python ml_comparator_research/hrir_former/prepare_hrir_former_data.py --sofa-root dependencies/Sonicom_HRTFs
python ml_comparator_research/hrir_former/train_hrir_former.py protocol --repo <HRIR-Former checkout> --mat ml_comparator_research/hrir_former/work/sonicom_protocol.mat --num-known 19 --out ml_comparator_research/hrir_former/work/protocol
python ml_comparator_research/hrir_former/export_hrir_former_sofas.py --repo <HRIR-Former checkout> --mat ml_comparator_research/hrir_former/work/sonicom_protocol.mat --ckpt-dir ml_comparator_research/hrir_former/work/protocol --sofa-root dependencies/Sonicom_HRTFs --out-root ml_sofas_without_node_replacement
```

Training writes a checkpoint after every epoch and resumes from it when rerun with the same arguments.
The `work/` folder is excluded from version control.
