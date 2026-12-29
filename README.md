# Neuronal Synchrony QC: a simulation-based pilot

**Can optical artifacts distort matched-condition comparisons of neuronal synchrony, and can background correction remove genuine coactivity?**

A small independent portfolio pilot for Maryam Hoseini, inspired by [CRC 1540 C03](https://www.crc1540-ebm.research.fau.eu/job-offers/). All data are synthetic. The simulation was designed, coded and run with AI assistance at my request. This is a measurement-quality exercise, not an epilepsy model or a study of matrix stiffness, and has no affiliation with the Kobow Lab.

![Synthetic paired contrasts](paired_synchrony_qc.png)

## Question and design

If two cultures yield different mean trace correlations, the difference might reflect biological coactivity, different optical backgrounds, or both. A background ROI could also contain cell-derived fluorescence. We simulate paired recordings as a small controlled stress test.

- 32 traces per simulated recording, 600 time frames, 100 independent random seeds per scenario.
- Bernoulli event trains with probability 0.035 per frame, convolved with an exponentially decaying kernel. The comparison has either the same independent events as the reference or a shared-event mixture (copy probability 0.5). The marginal event probability is preserved.
- Add independent Gaussian noise and optionally a sinusoidal shared optical drift. Simulate a measured background as drift plus noise and 0, 0.25 or 1.0 times the centered mean clean cellular trace. These coefficients are illustrative relative amplitudes, not measured percentages of ROI contamination.
- Compare mean pairwise Pearson correlation across a matched pair of recordings before and after regressing out background plus intercept.
- Evaluate the difference against the drift-free **noisy** reference contrast, using the same seeds to isolate changes under controlled conditions. Cells and cell pairs are not independent experimental replicates; the independent unit here is a simulated seed. No p-values or clinical inference.

## Results (executed, synthetic data only)

Mean paired change in correlation across 100 seeds:

| Scenario | Background leakage | Drift-free reference | Observed | Adjusted |
|---|---:|---:|---:|---:|
| Null / unequal drift | 0% | 0.000 | 0.486 | 0.023 |
| Signal / equal drift | 0% | 0.195 | 0.102 | 0.191 |
| Signal / equal drift | 25% | 0.195 | 0.102 | 0.122 |
| Signal / equal drift | 100% | 0.195 | 0.102 | 0.007 |
| Signal / unequal drift | 0% | 0.195 | 0.588 | 0.213 |

The full scenario grid and recording-level contrasts are included. Points in the plot are simulation means; bars are 10th–90th percentiles over seeds, not confidence intervals. When the measured background contained only optical drift and noise, regression reduced the spurious null contrast and mostly recovered the drift-free contrast. When the background contained cellular signal, regression attenuated the genuine simulated coactivity difference, almost eliminating it at the largest leakage coefficient. The example motivates measurement controls rather than recommending universal regression.

## Reproduce

Tested with Python 3.12.16 and the versions in `requirements.txt`.

```bash
python -m venv .venv
# Activate the environment for your operating system:
# macOS/Linux: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python pilot.py
```

The script generates `paired_contrasts.csv`, `summary.csv`, and `paired_synchrony_qc.png`. Assertions check finite results, expected row count, a zero drift-free contrast in the constructed null, and invariance to background leakage before correction.

## What I would discuss with an experimental team

1. How are background regions selected in 2D and 3D neuronal cultures? Do relevant imaging settings vary with matrix condition?
2. Which quality controls can distinguish shared illumination/motion changes from genuine network coactivity?
3. With the team's guidance and adequately replicated recordings, compare image-derived and electrode-derived readouts, using culture or recording as the relevant unit and preserving matched isogenic/rescue comparisons.
4. Only then ask how neuronal coactivity relates to measured matrix properties or transcriptomic changes.

Limitations: a simplistic additive drift, event kinetics, and simulated background; no pixel images, motion, heterogeneous fluorescence, spike inference, neuronal network biophysics, actual genotype, mechanical measurements, or patient data. Shared random numbers are deliberately used for synthetic paired controls, unlike real biological matched replicates. Correlation is a coactivity measure, not proof of synaptic connectivity, seizures, or causal effects.

## Scientific context

- [Official project C03 description and openings](https://www.crc1540-ebm.research.fau.eu/job-offers/)
- [CRC 1540 Annual Report 2025, project C03](https://www.crc1540-ebm.research.fau.eu/files/2025/12/EBM_Annual_Report_2025.pdf#page=41), which describes calcium imaging and evaluations of network synchrony.
- [Kobow Lab research](https://kobowlab.org/home/current-projects/), including the relationship between matrix properties and neuronal activity.

These sources motivate the question; they do not supply simulation data.
