# PGE spectral-noise calibration (σ_mon = 2.62 dB)

The paper's sensitivity analysis uses σ_mon = 2.62 dB, the median effective noise of the positive
spectral-gradient (PGE) cues, estimated from localisation responses with the two-stage
maximum-likelihood procedure of Barumerli et al. (2026). This folder holds the code of that
estimate; the per-participant results are in `results/pge_calibration/`.

## What was fitted

- **Model and procedure.** The Bayesian observer of Barumerli et al. (2023) with the two-stage fit
  of Barumerli et al. (2026): σ_ITD = 0.569 and σ_ILD = 1 dB fixed; stage 1 estimates response
  scatter (σ_motor) from the lateral angles of responses to targets with |lateral angle| ≤ 30°;
  stage 2 fits σ_spectral and the prior width σ_prior jointly by BADS, with σ_motor fixed. SHMAX
  template interpolation, 200 Monte Carlo samples per trial in each stage. Stage 1 is seeded
  (seed 42); the package draws the stage-2 Monte Carlo samples unseeded, so a refit reproduces
  stage 1 exactly but stage 2 only to within Monte Carlo and optimiser variability.
- **Changes to the published fit.** Two: the von Mises normaliser in the stage-1 likelihood is
  evaluated in scaled form (I0 overflows at large κ), and targets at exactly 30° lateral angle are
  kept in stage 1.
- **Features.** PGE cues (Barumerli et al., 2023): positive differences of adjacent 1-ERB gammatone
  band levels over 0.7–16 kHz, the band of the Fisher analysis, computed at the measured directions
  and then interpolated over direction.
- **Data.** SONICOM Multi-Experiment Auditory Localisation Dataset
  (<https://ecosystem.sonicom.eu/databases/58>), file `AXD_full_dataset_20260202.csv`, condition
  `Measured`: 5,742 trials from all 34 participants, each with their own SONICOM
  `FreeFieldCompMinPhase_48kHz` HRTF. The data are not redistributed here.

## Code

The fit uses the `bayesian_listener` package (<https://github.com/robaru/bayesian_listener>,
v0.3.0), which registers the PGE convention but does not implement it.

| File | Purpose |
|---|---|
| `pge.py` | the PGE representation, a listener class that uses it over 0.7–16 kHz, and the two-stage fit with the two changes above |
| `run_pge_population_fit.py` | resumable participant-wise fits → `results/pge_calibration/pge_population_fits.csv` |
| `summarise_pge_population_fit.py` | parameter-bound flags, population summary, bootstrap intervals and leave-one-out medians → `pge_population_fits.summary.json` |

To reproduce, install `requirements.txt`, place the response table in `data/` and the 34 SOFA
files anywhere under `data/sonicom_hrtf/`, and run

```
python scripts/pge_calibration/run_pge_population_fit.py
python scripts/pge_calibration/summarise_pge_population_fit.py
```

The fit takes about 13 min per participant (median); `--participants` runs a subset, and
participants already fitted are skipped.

## Results (34 participants, all fits converged)

| Parameter | Median | IQR | Range |
|---|---|---|---|
| σ_spectral (PGE), dB | **2.62** | 2.14–3.10 | 1.34–5.14 |
| σ_motor, deg | 12.2 | 7.1–17.5 | 3.4–33.4 |
| σ_prior, deg | 52 | 29–93 | 4–180 |

- Bootstrap 95% interval of the σ_spectral median: 2.34–2.86 dB; leave-one-out medians:
  2.57–2.67 dB.
- One fit lies near a parameter bound (P0259, prior width). Excluding it gives a median of 2.67 dB.
- Correlation between σ_spectral and σ_prior across participants: Pearson r = −0.53
  (Spearman −0.52).

## Interpretation

The estimate is an effective PGE observation noise for this observer (cue extraction, template
interpolation, prior, response model, target set and likelihood), calibrated to localisation
behaviour. It is not a PGE discrimination threshold. Across participants, a larger fitted spectral
noise goes with a narrower fitted prior, so the two parameters are partly traded against each
other. The parameter-recovery study of Barumerli et al. (2026) used spectral amplitudes, so
recovery for PGE features is not established.

## References

- R. Barumerli et al., "A Bayesian model for human directional localization of broadband static
  sound sources," *Acta Acust.*, vol. 7, Art. no. 12, 2023.
- R. Barumerli et al., "Statistical validation and full-sphere extension of a Bayesian model for
  human static sound localisation," *Acta Acust.*, vol. 10, Art. no. 89, 2026,
  doi:10.1051/aacus/2026084.
