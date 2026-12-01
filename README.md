# PaperSensors

Data and code for the manuscript *Systems for monitoring and prevention of sleepiness in truck drivers* (Sensors, in preparation).

The study asks whether alerts from driver-monitoring sensors (eye closure, yawning, inattention) follow the same 24-hour pattern as road accidents, and how well each sensor tracks the accidents of its own fleet. Three transport providers (companies A, B and C) of a large Brazilian wood-transport company, each using a different camera-based sensor, are compared with all wood-transport accidents of the 43 contracted providers and with accidents on Brazilian federal highways.

## Repository layout

```
data/hourly_data.csv          single input file: 24 rows (hour 0–23), all series used in the paper
src/papersensors.py           Python port of the analysis (moving average, z-score, cosinor, Bingham CIs, regression)
src/peak_timing.py            peak timing of alerts vs accidents, weighted by number of events (Table 5, Fig. 7)
notebooks/reproduce_results.ipynb   reproduces every table and figure from the CSV
figures/                      figures and tables written by the notebook
matlab/                       original MATLAB prototypes (kept for reference)
  ├── cosinor.m, CIcalc.m     cosinor fit and confidence limits
  ├── DataSetProvider.m, E3.m, E5.m, E9.m, E9att.m, Sensores.m, Final.m, paper.m
  ├── import/                 scripts that read the raw spreadsheets (raw files are NOT published)
  └── data/                   aggregated hourly .mat files used by the scripts
```

## Quick start

```bash
pip install -r requirements.txt
jupyter nbconvert --to notebook --execute --inplace notebooks/reproduce_results.ipynb
```

Table 5 and Figure 7 (peak timing) are produced by `cd src && python peak_timing.py`.

Or open the notebook and run all cells. It runs in a few seconds and ends with a check that the code reproduces the values of the original draft.

## Methods

### Data

| Source | Content |
|---|---|
| Wood-transport company (43 contracted providers) | 227 accidents with time of day |
| Company A | 48 accidents; 4,349 eye-closure alerts (2018 + 2019 logs); drivers on duty per hour |
| Company B | 19 accidents; 40,900 yawn alerts; drivers on duty per hour |
| Company C | 42 accidents; 2,895 attention and 6,149 yawn alerts; drivers on duty per hour |
| Federal Highway Police (PRF) | 1,464,044 accidents on federal highways, by hour |
| DNIT traffic counts, 2014–2017 | mean hourly vehicle flow (both directions) |

Column dictionary of `data/hourly_data.csv`:

| Column | Meaning |
|---|---|
| `hour` | hour of day (0–23) |
| `drivers_A/B/C` | drivers on duty in that hour |
| `accidents_A/B/C` | accidents of each company |
| `wood_accidents` | accidents of all 43 providers |
| `alerts_A_eye_closure_2018`, `alerts_A_eye_closure_2019` | company A sensor alerts, by log year |
| `alerts_B_yawn`, `alerts_C_attention`, `alerts_C_yawn` | sensor alerts |
| `highway_accidents_PRF` | PRF accidents on federal highways |
| `highway_flow_DNIT` | DNIT mean hourly flow, 2014–2017 |

In the MATLAB code the companies are named E3 (A), E5 (B) and E9 (C).

### Pre-processing

For each hourly series *x* (accidents or sensor alerts) and its exposure *d* (drivers on duty in that hour):

1. 3-point centred moving average, shrinking at the ends (MATLAB `movmean(x,3)`), applied to the counts;
2. division by the number of drivers on duty: `movmean(x,3) ./ d`;
3. standardization: `zscore(...)` (sample standard deviation).

The wood-transport reference curve (227 accidents of all 43 providers) is smoothed and standardized but **not** normalized, because there is no work schedule for the providers as a whole. (The first draft divided it by company C's roster; that version is recomputed in the notebook only to check the original numbers, since it biases the comparison towards company C's sensors.) Highway accidents are expressed as a risk, PRF accidents divided by the DNIT mean flow for the same hour.

### Cosinor model

A single-component 24-h cosinor is fitted by least squares (Nelson et al., 1979):

y(t) = M + A·cos(2πt/24 + φ)

with mesor *M*, amplitude *A* and acrophase *φ*. The peak time is −φ·24/2π. 95 % confidence limits for *A* and *φ* come from the joint confidence ellipse of Bingham et al. (1982), as in `CIcalc.m`. Goodness of fit (R², p) is the linear regression of the observed series on the fitted curve (MATLAB `fitlm`). The notebook also reports the zero-amplitude F-test.

### Association between sensors and accidents

Simple linear regression (`fitlm`) between z-scored sensor alerts and z-scored accidents, either:

* for all wood-transport accidents (227, all providers), or
* for the company's own accidents, at the same hour and with alerts lagged by one hour.

### Peak timing and rate of change (Table 5, Fig. 7)

z-scores give every series the same weight, although the series range from 227 accidents to 40,900 alerts. Peak times were therefore also estimated with a quasi-Poisson cosinor fitted to the raw hourly counts, with log(drivers on duty) as offset (no offset for the wood-transport accidents):

log E[y(t)] = b0 + b1·cos(2πt/24) + b2·sin(2πt/24) + log(drivers(t)),  peak = atan2(b2, b1)·24/2π

The Pearson dispersion factor φ measures how bursty the alerts are; n/φ is the number of effectively independent events. Uncertainty of each peak and of the lag between each sensor peak and the accident peak comes from 20,000 independent draws of the fitted coefficients. `P(later)` is the share of draws in which the sensor peaks after the accidents. The fastest rise is the one-hour interval with the largest increase of the smoothed alerts per driver.

### Notes on the original code

* `cosinor.m` reports the p-value with `fpdf` (the F density) instead of the upper tail `1 - fcdf`. The p-values are therefore too small (for Eq. 1: 7.2e-15 instead of 1.2e-13). The Python port uses the correct tail; the p-values reported in the paper come from `fitlm` and are unaffected.
* In `Final.m` and `paper.m` some legends were swapped between sensors. The labels used here (A eye closure, B yawn, C attention, C yawn) were checked against the source data.
* Company A alerts are the sum of the 2018 and 2019 logs.
* Because all series share the same driver denominator and are smoothed, adjacent hours are not independent. The p-values of the regressions should be read as descriptive.

## Main results

| Series | Amplitude (95 % CI) | Peak (95 % CI) | R² | p |
|---|---|---|---|---|
| Wood-transport accidents (all providers) | 1.16 (0.73–1.59) | 03:11 (01:45–04:38) | 0.707 | 2.7e-7 |
| A – eye-closure alerts | 1.12 (0.65–1.59) | 04:40 (03:01–06:20) | 0.650 | 1.9e-6 |
| B – yawn alerts | 1.13 (0.66–1.59) | 04:08 (02:31–05:45) | 0.661 | 1.4e-6 |
| C – attention alerts | 0.93 (0.34–1.52) | 03:27 (00:49–06:06) | 0.448 | 3.5e-4 |
| C – yawn alerts | 1.30 (1.02–1.57) | 02:33 (01:45–03:22) | 0.880 | 1.3e-11 |
| Federal highways (accidents ÷ flow) | 1.24 (0.89–1.59) | 00:25 | 0.807 | 2.6e-9 |

| Sensor | R² vs all wood-transport accidents | R² vs own-company accidents |
|---|---|---|
| A – eye closure | 0.229 | 0.783 (p = 9.3e-9) |
| B – yawn | 0.425 | 0.159 (p = 0.054) |
| C – attention | 0.265 | 0.100 (p = 0.13) |
| C – yawn | 0.660 | 0.221 (p = 0.020) |

| Series | Events | φ | Effective events | Peak (95 % CI) | Lag vs accidents, h (95 % CI) | P(later) | Fastest rise |
|---|---|---|---|---|---|---|---|
| Wood-transport accidents | 227 | 1.0 | 227 | 03:05 (00:25–05:45) | — | — | — |
| A – eye closure | 4,349 | 24.2 | 180 | 04:46 (03:29–06:04) | +1.7 (−1.3 to +4.7) | 0.88 | 23:00–00:00 |
| B – yawn | 40,900 | 52.8 | 775 | 04:08 (02:53–05:23) | +1.1 (−1.9 to +4.0) | 0.77 | 23:00–00:00 |
| C – attention | 2,895 | 33.5 | 86 | 04:12 (01:09–07:13) | +1.1 (−3.0 to +5.2) | 0.72 | 01:00–02:00 |
| C – yawn | 6,149 | 10.8 | 571 | 02:33 (01:57–03:10) | −0.5 (−3.3 to +2.2) | 0.35 | 00:00–01:00 |

Alerts accelerate 1.5–3.5 h before the accident peak, while the number of alerts peaks after it in three of the four sensors: the rate of change of fleet alerts is a candidate early-warning signal for the high-risk period.

## Data privacy

Only hourly aggregates are published. The raw monitoring spreadsheets contain driver names and vehicle plates and are not included. The scripts in `matlab/import/` expect them in `matlab/raw/`, which is git-ignored. The full PRF accident database (~400 MB) is publicly available from the Federal Highway Police open-data portal and is also not included, only its hourly totals. Company and provider names are anonymized.

## AI-assistance statement

The Python port, the notebook and this README were prepared with the assistance of Claude (Anthropic). The authors checked every reported value against the original MATLAB results.

## References

* Nelson W., Tong Y.L., Lee J.K., Halberg F. (1979). Methods for cosinor-rhythmometry. *Chronobiologia* 6, 305–323.
* Bingham C., Arbogast B., Guillaume G.C., Lee J.K., Halberg F. (1982). Inferential statistical methods for estimating and comparing cosinor parameters. *Chronobiologia* 9, 397–439.
