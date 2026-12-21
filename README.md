# Fisher Information as a Measure of Spatial Discriminability in HRTF Upsampling

Code, results and manuscript for the paper *Fisher Information as a Measure of Spatial
Discriminability in HRTF Upsampling*.

![Median CRB ellipses](paper/figures/median_crb_ellipses.png)

Signal-domain metrics compare each reconstructed HRTF with the measured one at the same direction. Localisation models predict where a listener would point when presented with the reconstruction, inferring the source direction from templates learned from their measured HRTFs. Neither directly assesses whether the reconstruction preserves the listener's ability to tell neighbouring directions apart, which depends on how the auditory cues change from one direction to the next.

At every direction, the Fisher information of the auditory cues with respect to source direction gives a tensor that defines a local discrimination ellipse. Comparing the tensors of the measured and reconstructed HRTFs shows how far the reconstruction preserves that ellipse.

This work builds on the research of Pavão et al., "Natural ITD statistics predict human auditory spatial perception" (*eLife*, 2020), which related Fisher information derived from HRTF statistics to human spatial perception, and on the Bayesian localisation modelling of Barumerli et al., "A Bayesian model for human directional localisation of broadband static sound sources" (*Acta Acustica*, 2023) and "Statistical validation and full-sphere extension of a Bayesian model for human static sound localisation" (*Acta Acustica*, 2026).

The compiled paper is [`paper/Fisher_Rao_HRTF_Evaluation.pdf`](paper/Fisher_Rao_HRTF_Evaluation.pdf).

## Repository layout

```
paper/                       manuscript (.tex, .pdf), its figures/ and tables/, build script
run_evaluation.m             entry point for the reported 41-subject evaluation (MATLAB)
matlab/                      evaluation engine: signal metrics, Fisher tensors, Bayesian observer
  fisher_rao_config.m          every setting of the reported evaluation
  run_fisher_rao_evaluation.m  run loop (resumable, one row at a time)
  private/                     the engine's functions; map in matlab/README.md
  compatibility/               two shims for current MATLAB (matlab/compatibility/README.md)
  postprocessing/              merge of parallel workers; Barumerli response covariances
scripts/                     Python analysis, tables and figures
  fisher_lib.py                reads the tensor files; tensors, AIRM, thresholds from Gram matrices
  cue_fields/                  cue-field roughness and sparse-fit aliasing analyses
  pge_calibration/             the sigma_mon = 2.62 dB calibration
results/
  evaluation/                reported results: one row per subject x method x retention level,
                             plus analysis/ summaries (correlations, paired comparisons, thresholds,
                             template-matched sensitivity, cue-field roughness)
  audits/                    Barumerli response covariances used for the ellipse figure
  pge_calibration/           per-participant sigma_spectral fits
ml_comparator_research/      how the RANF, FSP-AE and HRIR-Former fields were produced: the shared protocol
                             (comparator_protocol/outputs/hu_hrtfformer_protocol.json: seed-0
                             162/41 subject split and the four sparse masks), the SONICOM adapters,
                             and the staging of their complete model-generated fields
EXTERNAL_DEPENDENCIES.md     datasets, toolboxes and model outputs needed for the full evaluation
requirements.txt             Python packages for scripts/
```

## Evaluation settings (reported results)

- SONICOM `P####_FreeFieldCompMinPhase_48kHz.sofa` files (measured HRIRs with interaural delays),
  41 held-out subjects, retention levels N = 100, 19, 5 and 3 directions.
- Methods: SUpDEq-SH, SUpDEq-MCA, SUpDEq-Natural-MCA, SUpDEq-Bary-MCA, RANF, FSP-AE and HRIR-Former.
  The three neural methods are evaluated on their complete model-generated fields, without retained-node
  replacement. HRIR-Former was retrained on the protocol split
  ([`ml_comparator_research/hrir_former/`](ml_comparator_research/hrir_former/README.md)).
- Common 16 kHz low-pass filtering: every field, reference and reconstructed, is low-passed with the same
  linear-phase FIR before feature extraction, and the gammatone filterbank stops at 16 kHz. This
  applies to the Fisher cues and to the Bayesian observer. LSD is reported over 20 Hz to 16 kHz for
  every method (FSP-AE has no output above 16 kHz).
- Fisher tensor: positive spectral-gradient (PGE), ILD and transformed-ITD cues, spherical-harmonic
  order 6, sigma_mon = 1.25 dB (2.62 dB as a sensitivity analysis; that value is a
  maximum-likelihood calibration on SONICOM localisation data, documented in
  [`scripts/pge_calibration/`](scripts/pge_calibration/README.md)).
- Bayesian observer (AMT `barumerli2023`): band-level spectral features, MAP estimation,
  sigma_spectral = 4 dB, AMT 1.6 defaults otherwise, 300 repetitions per direction.
- Reconstructions whose interpolation stage is undefined (barycentric where the retained directions
  do not surround the listener; natural-neighbour at N = 5 and 3), or that contain non-finite or
  all-zero HRIRs, are reported as not applicable rather than scored.

## Reproducing the results

### 1. Evaluation (MATLAB)

Requires MATLAB (Signal Processing and Statistics toolboxes), AMT 1.6 with the SOFA Toolbox, SUpDEq
and its bundled third-party code, the SONICOM SOFA files under `dependencies/`, and the RANF,
FSP-AE and HRIR-Former reconstructions under `ml_sofas_without_node_replacement/<METHOD>/N###/Sonicom_<id>.sofa`.
None of these are distributed here; see [`EXTERNAL_DEPENDENCIES.md`](EXTERNAL_DEPENDENCIES.md).

```matlab
run_evaluation("smoke")                                         % one subject, quick check
run_evaluation("fisher")                                        % all rows, no observer
run_evaluation("full", [10 37 73 89 141 168 191], "evaluation_w1")   % one worker
run_evaluation("method", [10 22 26 30 32], "evaluation_hf_w1", "HRIR_Former")   % one method, one worker
```

Every setting is in `matlab/fisher_rao_config.m`; the phases above only choose the output folder,
the subjects and whether the observer runs. A run evaluates one row at a time and checkpoints after
each, so an interrupted run resumes where it stopped.

The observer is slow, so the reported results were produced by splitting the 41 subjects across
parallel `"full"` workers, one MATLAB process each, and merging them:

```matlab
addpath matlab/postprocessing
merge_worker_runs           % results/evaluation_w*, then evaluation_hf_w* -> results/evaluation
```

Workers are merged in order, and a later worker replaces every row of any subject x method it
contains, so a subject interrupted in one worker can simply be rerun in a new one, and a one-method
run adds that method's rows. The merge checks that every
protocol row is present exactly once and that every observer row used 300 repetitions. The
Barumerli response covariances for the ellipse figure come from
`matlab/postprocessing/compute_barumerli_response_covariance.m`.

On Windows, do not select text in a worker's console window: QuickEdit mode pauses the process
until the selection is cleared.

### 2. Analysis, tables and figures (Python)

```bash
python -m pip install -r requirements.txt
python scripts/analyse_results.py results/evaluation
python scripts/signed_scale.py
python scripts/airm_decomposition.py
python scripts/write_tables.py              # -> paper/tables/
python scripts/plot_summary_figures.py      # -> paper/figures/ (AIRM, observer, metric figures)
python scripts/plot_ellipse_figures.py      # -> paper/figures/ellipse_comparison.png
python scripts/matched_observer.py          # -> matched_observer.npz (needs reference_cues.npz, step 3)
python scripts/response_shape.py           # -> response_covariance_shape.json (needs the tensor files)
```

`matched_observer.py` simulates the localisation observer's decision and response stages (MAP, 11.5 deg prior,
14 deg sensorimotor scatter) on the reference tensor's own cue field and noise, at the 96 directions of the
ellipse figure; `response_shape.py` reports the axis ratio of its responses beside that of the evaluation's
observer. It is the vectorised form of `run_evaluation("observer", ids, name)` (`matlab/run_matched_observer.m`),
which calls the AMT model itself (about 13 minutes per subject); `response_shape.py` compares the two for
subject 10, whose MATLAB output is stored in `results/audits/matched_observer_matlab_subject_0010.mat`.

`python scripts/plot_macadam_ellipses.py` draws Fig. 1b, MacAdam's (1942) colour-matching ellipses, from
the parameters in `scripts/data/macadam1942_pgn.csv` (Wyszecki and Fielder 1971, Table III) and the CIE 1931
spectral locus in `scripts/data/cie1931_spectral_locus.csv`. Fig. 1a (`paper/figures/starch1905_fig25.png`) is
Fig. 25 of Starch (1905), cropped from a scan of the monograph. The sampling-scheme figure
(`paper/figures/sampling_scheme_overview.pdf`), a drawing of the four protocol masks, is included as a static
file. None of these depends on the evaluation.

`analyse_results.py`, `signed_scale.py` and `airm_decomposition.py` read the per-subject tensor files in
`results/evaluation/metric_tensors/`, which are produced by step 1 and are too large to keep in
git; they can also be downloaded from Zenodo (see [Local data](#local-data-not-in-git)). The analysis first checks that recomputing the AIRM from the stored per-cue-family Gram
matrices reproduces the MATLAB values, then recomputes the tensors for SH orders 4 and 8 and for
sigma_mon = 2.62 dB without re-extracting cues. Its outputs are committed in
`results/evaluation/analysis/`, so the table and figure scripts run without the tensor files.

`sh_cross_validation.py` measures how well spherical-harmonic fits of each order predict the observer's cues at
held-out measured directions (ten-fold, rms d' under the paper's noise). It reads SONICOM SOFA files:

```bash
python scripts/sh_cross_validation.py --hrtf-dir data/sonicom_hrtf
```

### 3. Cue-field roughness and sparse-fit aliasing (Python)

These analyses support the scale caveat in the threshold section and the aliasing explanation in the
discussion. They work on the cue fields of the measured HRTFs directly, with a Python port of the
MATLAB cue pipeline (`scripts/cue_fields/cue_pipeline.py`, which reproduces the MATLAB Fisher tensors
to a maximum pointwise AIRM of 4e-7), and need the SONICOM SOFA files but no evaluation outputs.

```bash
cd scripts/cue_fields
python extract_reference_cues.py   # cue fields of the 41 test subjects (cached, not tracked)
python cue_roughness.py            # -> results/evaluation/analysis/cue_fields/roughness_*.csv
python sparse_fit_aliasing.py      # -> results/evaluation/analysis/cue_fields/sparse_fit_energy.csv
```

Thresholds of the dense reference at SH orders 4, 6 and 8 are written by
`analyse_results.py` to `results/evaluation/analysis/thresholds_by_order.csv`.

### 4. Template-matched sensitivity

The discussion conjectures that spurious Fisher-information gains act as losses for a listener who
decodes with templates from their own ears. `run_evaluation("tensors", ids, name)` reruns
the signal metrics and Fisher tensors without the observer, and also saves the cross terms
J_target' J_recon needed for that observer; split the subjects across parallel processes as for the
full run. Then:

```bash
python scripts/template_matched_sensitivity.py "results/evaluation_tensors*" "results/evaluation_hf_w*"
```

The cross terms of the six original methods are in the "tensors" runs and those of HRIR-Former in its
"method" runs; the files that the "full" runs copied into `results/evaluation` hold none for the six
original methods. With the Zenodo tensor files unzipped into `results/evaluation`, which hold the cross
terms of every method, `python scripts/template_matched_sensitivity.py results/evaluation` gives the same rows.

Outputs: `results/evaluation/analysis/template_matched_rows.csv` (per subject x method x
retention level) and `template_matched_summary.csv` (medians over subjects), each for all cues and
separately for spectral and interaural cues. The tensor files themselves are not tracked.

### 5. SH order

`order_identifiability.py` measures, on the dense reference fields of the 34 heads of the SONICOM
localisation dataset, the rank and conditioning of the SH basis on the measured directions, the change
of the Fisher tensor between successive orders, the reference thresholds by order, and a ten-fold
cross-validation of the cue difference between neighbouring measured directions:

```bash
cd scripts/cue_fields && python order_identifiability.py   # -> results/evaluation/analysis/cue_fields/order_identifiability.json
```

The evaluation at SH orders 4 to 11 reruns the signal metrics and Fisher tensors without the observer,
storing Gram matrices at each order; split the subjects across parallel processes:

```matlab
run_evaluation("orders", [10 37 73 89 141 168 191], "evaluation_orders_w1")   % one worker
```

then

```bash
python scripts/order_sensitivity.py "results/evaluation_orders_w*" "results/evaluation_hf_w*"
python scripts/order_sensitivity.py results/evaluation   # from the Zenodo files
```

The HRIR-Former "method" runs (`run_evaluation("method", ...)`) store Gram matrices at orders 4 to 11 as
well, so their folders are read alongside the "orders" runs.

writes `order_sensitivity_rows.csv`, `order_sensitivity_cells.csv`, `order_sensitivity_tau.csv` and
`order_sensitivity_thresholds.csv` to `results/evaluation/analysis/`.
With `--sigma-mon 2.62` the same files are written with the suffix `_mon2.62`.
The per-subject tensor files of these runs are not committed; the CSVs are.

### 6. Boundary check

The SONICOM grid has no directions below -45 deg elevation, so the order-6 SH fit is unconstrained
there. Two scripts check whether this edge distorts the results:

```bash
python scripts/boundary_sensitivity.py results/evaluation   # needs the tensor files
cd scripts/cue_fields && python boundary_raw_vs_sh.py        # needs reference_cues.npz (step 3)
```

The first recomputes every mean AIRM over all directions, without the -45 deg ring and without the
-45 and -30 deg rings (`analysis/boundary_sensitivity_*.csv`). The second compares the reference
tensors ring by ring with finite differences of the measured cues
(`analysis/cue_fields/boundary_raw_vs_sh.csv`). The elevation component of the reference tensor on
the -45 deg ring is inflated by the fit: it is 3.5 times that on the -30 deg ring, whereas the
measured cues change less between -45 and -30 deg than between -30 and -20 deg (ratio 0.6). The
azimuth component agrees with the measured cues (ratios 1.27 and 1.20).
Excluding the ring changes cohort mean AIRM by at most 9% (14% without both rings) and leaves every
method ranking and every sign of the scale error unchanged.

### 6. Paper

```powershell
paper/build_paper.ps1          # or: cd paper; latexmk -pdf Fisher_Rao_HRTF_Evaluation.tex
```

`scripts/paper_numbers.py` is the register of the paper's result numbers: it ties each number in the
results and discussion to the stored result it comes from, checks that the stored value rounds to the
number as printed, and regenerates the four tables to check that they match `paper/tables/`. It reads
only committed files and writes `results/paper_numbers.csv`.

```bash
python scripts/paper_numbers.py
```

## Local data (not in git)

The evaluation reads and writes large files that git ignores. In a working copy they sit inside the
project folder:

```
dependencies/                        toolboxes and SONICOM SOFA files (EXTERNAL_DEPENDENCIES.md)
ml_sofas_without_node_replacement/   RANF, FSP-AE and HRIR-Former test fields, <METHOD>/N###/Sonicom_<id>.sofa
results/evaluation/metric_tensors/   tensor files behind results/evaluation/full_evaluation_summary.csv,
                                     one folder per subject, copied from the worker named in its
                                     sourceWorker column
results/evaluation_w1 ... w15/       the parallel "full" runs (signal, Fisher, observer) merged into
                                     results/evaluation; where a subject was re-run, only the later
                                     worker's copy is used
results/evaluation_tensors_w1 ... w4/  "tensors" runs: the same tensors plus the cross terms read by
                                     scripts/template_matched_sensitivity.py
results/evaluation_hf_w1 ... w8/     HRIR-Former "method" runs (observer, Gram matrices at orders 4 to 11,
                                     cross terms), merged into results/evaluation
results/evaluation_sequential/       "fisher" run of the six original methods' 984 rows without the observer; its signal
                                     and Fisher values are identical to the reported ones
results/evaluation_smoke/            smoke run (subject 10, 20 observer repetitions), made before the
                                     closed-hull check for SUpDEq-Bary was added
results/evaluation/analysis/cue_fields/reference_cues.npz   cached cue fields (step 3)
```

The tensor files are archived on Zenodo, [10.5281/zenodo.25502351](https://doi.org/10.5281/zenodo.25502351), as assembled by
`python scripts/build_zenodo_pack.py` from the run folders:

- `metric_tensors.zip`: per subject, the reference and HRIR-Former from the HRIR-Former "method" runs and
  the six original methods from the "orders" runs. Every file holds the per-cue-family Gram matrices at SH
  orders 4 to 11 and every reconstruction file the cross terms; the tensors equal those of the files behind
  the summary CSV, and the Gram matrices and cross terms at orders 4, 6 and 8 equal those of the "tensors"
  runs. Unzip it into `results/evaluation/`.
- `SHA256SUMS.txt`: a checksum for every tensor file, with paths relative to `results/`.

With it unzipped, the analyses of steps 2, 4 and 5 run without MATLAB.

## Licence

The code and results are released under the MIT licence ([`LICENSE`](LICENSE)).
`matlab/compatibility/sfs_findvoronoi/findvoronoi.m` is from the SFS Toolbox (MIT, original notice
retained). The manuscript in `paper/` is not covered by the MIT
licence.

## Data access

The SONICOM HRTFs, the toolboxes and the comparator model repositories should be obtained from their original sources. The Fisher information tensors are archived on Zenodo at [10.5281/zenodo.25502351](https://doi.org/10.5281/zenodo.25502351) under CC BY 4.0.

Questions about the evaluation protocol are welcome; please open an issue or contact the author. I'm happy to help make the method as straightforward as possible to apply to other upsampling methods.