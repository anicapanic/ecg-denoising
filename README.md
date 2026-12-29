# ECG Denoising

A MATLAB comparison of twelve digital signal processing methods for removing noise from ECG signals. It measures how much noise each method removes and how much it changes the ECG itself. Developed as the bachelor's thesis *Uklanjanje šuma iz EKG signala metodama digitalne obrade signala* (ECG Signal Denoising Using Digital Signal Processing Methods) at the School of Electrical Engineering, University of Belgrade (ETF), 2026.

## Problem

A filter that removes noise from an ECG also changes the ECG. The most sensitive part is the ST segment, a slow, low-amplitude part of the heartbeat used to recognize ischemia. An unsuitable filter can create a false ST elevation or depression, so the methods are compared by how well they preserve the signal, not only by how much noise they remove.

## Methods

| Noise | Code | Method |
|---|---|---|
| Baseline wander | BW1 | Butterworth high-pass, order 2, 0.5 Hz, single pass |
| | BW2 | Same filter, forward-backward (zero phase) |
| | BW3 | FIR high-pass, order 3000, 0.67 Hz |
| | BW4 | Two median filters, 200 ms and 600 ms |
| | BW5 | Wavelet transform (db8), level 8 approximation removed |
| Muscle noise | MA1 | Butterworth low-pass, order 2, 40 Hz, forward-backward |
| | MA2 | FIR low-pass, order 1000, 40 Hz |
| | MA3 | Savitzky-Golay filter, order 4, 17 samples |
| | MA4 | Wavelet soft thresholding (sym5, 4 levels, universal threshold) |
| Power line (50 Hz) | PL1 | IIR notch filters, Q = 30, forward-backward |
| | PL2 | FIR band-stop, order 1000 |
| | PL3 | Adaptive LMS filter with sine and cosine references |

The power line methods act on 50, 100 and 150 Hz. Electrode motion noise has no dedicated method, so all BW and MA methods are applied to it.

## Experiment

- **Signals**: 17 low-noise records from the MIT-BIH Arrhythmia Database, lead MLII, first 5 minutes of each
- **Reference**: each record's own baseline wander is removed with a cubic spline through the PQ segments
- **Noise**: real recordings of baseline wander, muscle noise and electrode motion from the MIT-BIH Noise Stress Test Database, and synthetic 50 Hz interference with varying frequency and amplitude
- **Noise levels**: SNR of 18, 12, 6 and 0 dB, one noise type at a time
- **Measures**: SNR improvement, RMSE and PRD; change of the ST level and R wave amplitude on every normal beat (types N, L and R); beat detection with a Pan-Tompkins detector

This gives 25 noise and method combinations (including unfiltered signals), 1700 evaluated signals in total.

## Results

Means over the 17 records at SNR = 6 dB. ΔST is the mean absolute change of the ST level at the J point, and ΔR is the mean change of the R wave amplitude.

| Noise | Method | SNR improvement (dB) | ΔST (µV) | ΔR (%) |
|---|---|---|---|---|
| Baseline wander | unfiltered | 0.00 | 17.4 | 0.0 |
| | BW1 | 4.98 | 201.3 | −6.4 |
| | **BW2** | **15.22** | **12.0** | **0.0** |
| | BW3 | 14.50 | 13.0 | 0.0 |
| | BW4 | 12.07 | 38.3 | 0.2 |
| | BW5 | 13.71 | 14.6 | 0.0 |
| Muscle noise | unfiltered | 0.00 | 142.9 | 1.9 |
| | MA1 | 1.16 | 121.0 | −2.1 |
| | MA2 | 0.45 | 137.0 | 1.5 |
| | MA3 | 0.84 | 127.5 | −0.1 |
| | MA4 | 1.25 | 181.7 | −23.3 |
| Power line | unfiltered | 0.00 | 220.1 | 6.3 |
| | PL1 | 27.83 | 9.8 | 0.0 |
| | PL2 | 30.32 | 12.8 | 0.0 |
| | PL3 | 15.89 | 31.0 | 0.1 |

![SNR improvement versus ST level change for all methods at 6 dB](docs/noise_removal_vs_st_change.png)

*Noise removal (x axis) against ST level change (y axis) at 6 dB, for baseline wander, muscle noise, electrode motion and power line interference. Lower right is better. Figure labels are in Serbian.*

- **Phase matters for baseline wander.** BW1 and BW2 use the same filter. Applied in a single pass, it shifts the ST level by about 200 µV, twice the 100 µV clinical threshold. Applied forward and backward, it changes it by 12 µV.
- **Power line interference is removed almost completely** by the notch and FIR filters, because it is separated from the ECG in frequency.
- **Muscle noise and electrode motion are not removed well enough** by any method, because their spectra overlap with the ECG. For electrode motion, BW2 to BW5 improve the SNR by 4.7 to 5.0 dB, but the ST change stays almost the same as without filtering.
- **More noise removed does not always mean a better preserved ECG.** MA4 removes the most muscle noise and raises the positive predictivity of beat detection at 0 dB from 84.5 % to 91.7 %, but it changes the ST level and the R wave the most.

![Two beats with baseline wander, before and after BW2 and BW1](docs/beat_baseline_wander.png)

*Two beats from record 100, with the least (left) and the most (right) added baseline wander. Top: noisy signal (orange) and reference (black). Bottom: outputs of BW2 (blue) and BW1 (red). The vertical lines mark the QRS onset, the J point and J + 60 ms.*

## Project structure

```
eksperiment.m           main experiment: all records, noise types, levels and methods
rad_*.m                 tables and figures for the thesis
procena_suma_zapisa.m   noise estimate used to select the records
prosecni_otkucaji.m     averaged clean beat of each record
provera_*.m             checks of the reference signal, ST points, notch filter and BW5
psd_ekg_sum.m           power spectra of the ECG and the noise
test_*.m                tests of single functions and methods on record 100
src/                    filters, data loading, beat detector and quality measures
rezultati/              experiment results and record noise estimates (CSV and MAT)
docs/                   figures used in this README
```

File names, comments and figure labels are in Serbian.

## Requirements

- MATLAB R2023a or newer. The code was developed in R2026b and older releases were not tested.
- Signal Processing Toolbox
- DSP System Toolbox (`iirnotch`)
- Wavelet Toolbox

## Running

1. Download the [MIT-BIH Arrhythmia Database](https://physionet.org/content/mitdb/1.0.0/) and the [MIT-BIH Noise Stress Test Database](https://physionet.org/content/nstdb/1.0.0/) from PhysioNet. They are not included here.
2. Put the `.dat`, `.hea` and `.atr` files of the records in `data/mitdb/`, and the `.dat` and `.hea` files of `bw`, `ma` and `em` in `data/nstdb/`. The WFDB Toolbox is not needed.
3. Set the MATLAB current folder to the root of this repository.
4. Run `eksperiment`. It overwrites `rezultati/eksperiment.csv` and `rezultati/eksperiment.mat`.
5. Run the `rad_*` scripts for the tables and figures. `rad_tabele_slike` needs only `eksperiment.mat`, so it works without the databases.

## Limitations

- Only one noise type is added at a time, and one segment of each noise recording is used.
- The power line interference is synthetic.
- The reference is an estimate of the clean signal, because the selected records also contain some noise.
- The MIT-BIH records are Holter recordings with a narrower bandwidth than a modern diagnostic ECG.
- The ST level is measured on single beats, while ECG devices measure it on an averaged beat.
- `iirnotch` is marked for removal in a future MATLAB release.

This is a student project and is not intended for clinical use.

## Data and attribution

The results and figures contain information from the MIT-BIH Arrhythmia Database and the MIT-BIH Noise Stress Test Database, which are made available under the [Open Data Commons Attribution License v1.0](https://opendatacommons.org/licenses/by/1-0/).

- Moody G. B., Mark R. G., "The Impact of the MIT-BIH Arrhythmia Database," *IEEE Engineering in Medicine and Biology Magazine*, vol. 20, no. 3, 2001, pp. 45–50.
- Moody G. B., Muldrow W. K., Mark R. G., "A noise stress test for arrhythmia detectors," *Computers in Cardiology*, vol. 11, 1984, pp. 381–384.
- Goldberger A. L., et al., "PhysioBank, PhysioToolkit, and PhysioNet: Components of a New Research Resource for Complex Physiologic Signals," *Circulation*, vol. 101, no. 23, 2000, pp. e215–e220.
- Pollard T., et al., "PhysioNet as a global platform for biomedical research," *Nature Health*, 2026.

The beat detector (`src/detekcija_r.m`) implements, with small simplifications, the algorithm from Pan J., Tompkins W. J., "A Real-Time QRS Detection Algorithm," *IEEE Transactions on Biomedical Engineering*, vol. BME-32, no. 3, 1985, pp. 230–236.
