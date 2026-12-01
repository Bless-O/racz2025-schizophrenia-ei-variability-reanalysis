#Reduced temporal Variability of corticaL E/I in schizophrenia: reproduction and robustness audit

An independent reproduction and robustness audit of:

> Racz, F. S. et al. (2025). *Reduced temporal variability of cortical excitation/inhibition ratio in schizophrenia.* Schizophrenia, 11, 20. https://doi.org/10.1038/s41537-025-00568-3

using the authors' openly shared data ([Zenodo 14808296](https://zenodo.org/records/14808296), CC BY 4.0) and code ([samuelracz/schizophrenia_EI_variability](https://github.com/samuelracz/schizophrenia_EI_variability)).

The paper reports that patients with schizophrenia (SZ, n = 30) show lower temporal variability of the high-frequency (20–45 Hz) aperiodic spectral slope, σ(β_hi), than healthy controls (HC, n = 31) in the dorsal attention network (DA), estimated with IRASA in 8 s windows over one 30 s eyes-closed segment per participant.

This repository asks how robust that result is to preprocessing, recording length, segment choice, muscle activity, oscillatory activity and medication.

**Part 1 (this release):** reproduction and robustness audit within the authors' pipeline.
**Part 2 (planned):** an independent pipeline compared like for like (see [Next](#next)).

---

## Summary of findings

| | Finding |
|---|---|
| Reproduction | The authors' code on their preprocessed data reproduces the paper exactly. |
| Preprocessing | A like-for-like rerun of their preprocessing from raw data keeps the direction but loses FDR significance (DA p = 0.008 → 0.060). |
| Recording length | Using the full 120 s instead of 30 s: DA p = 0.034, not significant after correction across networks. |
| Segment choice | Patients are lower in 23 of 24 block × network comparisons, but effect size varies widely between 30 s blocks (DA d = 0.12–0.68). |
| Pooled estimate | Across four 30 s blocks: SZ − HC = −0.031 [95% CI −0.060, −0.002], p = 0.039; no group × block interaction. |
| Muscle | Not explained by broadband (55–95 Hz) power fluctuation, which tracks σ strongly but does not differ by group. |
| Component | The group difference sits in the aperiodic component, not in oscillatory beta. |
| Medication | Not explained by clozapine, benzodiazepines or dose; higher dose goes with values closer to controls. |

**Interpretation.** Reduced σ(β_hi) in schizophrenia holds up in direction and in rough size (d ≈ 0.5). Its statistical significance depends on preprocessing and on which 30 s are analysed, and the published FDR-corrected result sits at the favourable end of that range. Thirty seconds per participant is too short to estimate this measure reliably. Whether the effect reflects E/I balance rests on the aperiodic slope as an E/I proxy, which this audit does not test.

---

## Data

- Raw: `sch_resting_64ch_ec.zip` (Neuroscan Curry, 1000 Hz, 60 EEG + auxiliary channels, about 2 min eyes closed); 77 participants, of whom 61 were analysed in the paper.
- Authors' preprocessed 30 s segments: 61 EDFs (256 Hz, 55 channels, average reference) in their GitHub repository.
- Clinical table: `schizophrenia_EI_dynamics_table.xlsx` (Zenodo).

Data are not redistributed here. Download them from the links above.

---

## Methods and results

### 1. Reproduction

The authors' repository ships one preprocessed `.mat` file. The other 60 were converted from their EDFs (`script_00a_edf_to_mat.m`; maximum difference 1.4 × 10⁻¹⁴, labels identical). Running `script_01` and `script_02` unchanged reproduces the paper:

| | HC | SZ | t | p | FDR p |
|---|---|---|---|---|---|
| DA σ(β_hi) | 0.1264 | 0.0955 | 2.735 | 0.0082 | 0.049 |

The PANSS positive correlation (ρ = −0.399, p = 0.030) and the demographics in Table 1 also match.

### 2. Preprocessing rerun (30 s, `paper30`)

`script_00b_rerun_preproc.m` reruns the authors' preprocessing template on the raw files, using the same 30 s segments (`fnames_times_ec.mat`), 55 channels, extended Infomax ICA, MARA and average reference. Differences from the template:

- FIR filters (EEGLAB `pop_eegfiltnew`); the paper reports a 4th-order Butterworth.
- The 150 Hz notch is dropped (above Nyquist at 256 Hz).
- ICA is seeded per participant (`rng(subj, 'twister')`, `'rndreset', 'no'`), so the run is reproducible.
- MARA is called directly with an explicit component list, to avoid a confirmation dialog in recent EEGLAB versions. Classification is unchanged.

**ICA rejection** (`script_03b_ica_rank_check.m`). The authors' per-participant component counts were recovered from the rank of their preprocessed data (the singular-value gap; the method is validated against the rerun's known counts in all 61 participants). They removed 50.2% of components on average; the rerun removed 41.3%. The counts correlate strongly between pipelines (ρ = 0.87), and the rerun kept more components in 51 of 61 participants (`CSVs/ica_kept_original_vs_rerun_paper30.csv`).

| DA σ(β_hi) | HC | SZ | t | p | FDR significant |
|---|---|---|---|---|---|
| Original | 0.1264 | 0.0955 | 2.735 | 0.0082 | yes |
| Rerun, 30 s | 0.1233 | 0.1007 | 1.917 | 0.060 | no |

Patients remain lower in all six networks, but nothing survives FDR at channel or network level.

### 3. Full recording (120 s, `first120`)

The same pipeline was applied to 0–120 s of every recording (rule fixed in advance; sch_123 runs from 10.9 s, after a recording marker, to the end). ICA then has about 10 samples per weight instead of about 2. IRASA used 57 windows per participant (56 for sch_009 and sch_044, whose recordings are slightly under 120 s; 46 for sch_123).

| DA σ(β_hi) | HC | SZ | t | p | d |
|---|---|---|---|---|---|
| Rerun, 120 s | 0.203 | 0.162 | 2.17 | 0.034 | 0.56 |

DA, SM and DMN reach uncorrected p < 0.05; none survives Benjamini–Hochberg correction across the six networks (DA q ≈ 0.10). Absolute σ values are higher than with 30 s because 57 windows sample more fluctuation than 12; only group contrasts are comparable across window lengths.

### 4. Segment choice (`script_04_segment_blocks.m`)

The 120 s results were split into four non-overlapping 30 s blocks (12 windows each, as in the paper). The ICA is common to all blocks, so differences between blocks come from the EEG, not from separate decompositions.

| DA block | n HC / SZ | p | d |
|---|---|---|---|
| 0–30 s | 31 / 30 | 0.367 | 0.21 |
| 30–60 s | 31 / 30 | 0.367 | 0.40 |
| 60–90 s | 31 / 30 | 0.135 | 0.12 |
| 90–120 s | 30 / 28 | 0.005 | 0.68 |
| Full 120 s | 31 / 30 | 0.034 | 0.56 |

Patients are lower in 23 of 24 block × network comparisons. A mixed model (σ ~ group × block + (1 | participant)) shows no group × block interaction (F(3, 233) = 1.42, p = 0.24). Without the interaction, the pooled group effect is −0.031 [−0.060, −0.002], p = 0.039. The authors' segment start times do not differ between groups (median 46 s SZ, 40 s HC; p = 0.60). The large effect in the last block is best read as the noisiest of four estimates of one modest difference.

### 5. Muscle activity (`script_05_emg_control.m`)

- **EMG channel:** not usable as a covariate. 18 recordings are at a flat floor (11 SZ, 7 HC), one is saturated, and the electrode site is not documented.
- **55–95 Hz scalp power variability** (muscle proxy, outside the slope-fitting range) strongly tracks σ (ρ = 0.67) but does not differ by group (p = 0.79). Controlling for it leaves the group effect intact: −0.037, p = 0.003.
- **20–45 Hz scalp power variability** tracks σ (ρ = 0.72) and is lower in SZ (p = 0.06). Controlling for it removes the group effect (−0.012, p = 0.41). This band overlaps the slope fit, so it is a near-equivalent description of the same signal, not an independent confound.

The group difference is therefore specific to 20–45 Hz fluctuation, not to broadband high-frequency noise. 55–95 Hz power is a proxy for muscle activity, not a direct measure.

### 6. Oscillatory versus aperiodic (`script_06_osc_vs_aperiodic.m`)

Using IRASA's separation per window: oscillatory beta (20–30 Hz) and upper-band (30–45 Hz) power above the aperiodic fit, and aperiodic (fractal) power level (20–45 Hz). Each was added to the muscle-adjusted model.

| Added covariate (SD over windows) | Group difference in covariate (p) | SZ − HC | p |
|---|---|---|---|
| None (muscle-adjusted baseline) | | −0.037 | 0.003 |
| Oscillatory 20–30 Hz | 0.23 | −0.032 | 0.006 |
| Oscillatory 30–45 Hz | 0.65 | −0.035 | 0.002 |
| Aperiodic level, 20–45 Hz | 0.064 | −0.022 | 0.074 |

The difference sits in the aperiodic component, consistent with the paper's framing. Slope and level both describe the fractal component, so this locates the effect rather than explaining it.

### 7. Medication (`script_07_medication.m`)

All patients were medicated: 13/30 clozapine, 9/30 benzodiazepines, median CPZ-equivalent dose 300 mg (n = 29).

| Muscle-adjusted model | n SZ | SZ − HC | p |
|---|---|---|---|
| All patients | 30 | −0.037 | 0.003 |
| Excluding clozapine | 17 | −0.039 | 0.010 |
| Excluding benzodiazepines | 21 | −0.033 | 0.021 |
| Excluding either | 11 | −0.029 | 0.098 |

Within patients, σ does not differ by clozapine (p = 0.87) or benzodiazepine use (p = 0.70). Higher CPZ dose goes with *higher* σ (ρ = +0.43, p = 0.018; muscle-adjusted ρ = +0.31, p = 0.11), that is, closer to controls. Dose is confounded with severity and chronicity, and illness cannot be separated from treatment in a fully medicated sample.

### Issues found in the original code

- `func_pairwise_FDR` omits the monotonicity step of Benjamini–Hochberg and can return adjusted p > 1. This does not change any conclusion here; the original DA value (0.049) is unaffected.
- In `script_02`, the `continue` used when a measure has no FDR-significant results also skips the collection of unadjusted results, so the "unadjusted" tables are incomplete.
- `script_01` hard-codes a 30 s recording length (`nseg`) and a `_30s.mat` filename suffix.
- PANSS correlations are computed only for FDR-significant features, so they could not be re-tested in the reruns.

---

## Repository layout

| Path | Contents |
|---|---|
| `script_00` – `script_03` | The authors' original scripts, unchanged |
| `script_00a`, `00b`, `01b`, `02b`, `03b`, `04` – `07`, `run_first120_overnight.m` | This reanalysis (run order below) |
| `functions/` | The authors' analysis functions, including IRASA (`functions/IRASA/`) |
| `miscellaneous/` | Channel montage, channel locations, segment times and demographics, from the authors' repository |
| `CSVs/` | Result tables from this reanalysis |

## Scripts (run order)

| Script | Purpose |
|---|---|
| `script_00a_edf_to_mat.m` | Convert the authors' EDFs to `.mat` for reproduction |
| `script_00b_rerun_preproc.m` | Preprocessing from raw Curry files (`WINDOW = 'paper30'` or `'first120'`) |
| `script_01b_rerun_IRASA.m` | IRASA in 8 s / 2 s windows; window count from data length |
| `script_02b_rerun_stats.m` | The authors' statistics with input/output folders changed (`RES`) |
| `run_first120_overnight.m` | Runs 00b → 01b → 02b with logging |
| `script_03b_ica_rank_check.m` | Recovers the authors' per-participant ICA counts |
| `script_04_segment_blocks.m` | 30 s block sensitivity and mixed model |
| `script_05_emg_control.m` | EMG and scalp high-frequency covariates |
| `script_06_osc_vs_aperiodic.m` | Oscillatory versus aperiodic decomposition |
| `script_07_medication.m` | Medication checks (reads `osc_vs_aperiodic_first120.csv` from the root) |

All scripts are run from the repository root. `script_01b` and `script_02b` are set to `first120`; change `WINDOW` / `RES` for `paper30`. The scripts write new CSVs to the repository root; the tables from this run are in `CSVs/`.

**Requirements:** MATLAB R2026a (Statistics and Machine Learning, Signal Processing toolboxes), EEGLAB 2025.1 or later with MARA 1.2, loadcurry 3.2.3 and firfilt.

## Licence

The scripts adapted from the authors' code, so this repository is released under GPL-3.0.

## Next

Part 2 will test whether the finding depends on two key processing choices. To isolate their effects, everything else stays as in Part 1 (participants, the 0–120 s recordings, 8 s windows with a 2 s step, network assignment and statistics), and two stages are swapped one at a time:

| | IRASA slope | specparam aperiodic exponent |
|---|---|---|
| **MARA** | Part 1 | new |
| **ICLabel** | new | new |

Comparing across rows will show the effect of the spectral model; comparing down columns will show the effect of artefact removal. The bottom-right cell uses neither of the authors' methods, so it tests whether the finding holds when both artefact removal and slope estimation are done differently.
