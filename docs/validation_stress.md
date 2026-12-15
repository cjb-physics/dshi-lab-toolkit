# Step 06C: computational stress validation

Version 0.5.2 adds a separate synthetic stress module and model-conditional
single-trace RF-width bootstrap. It does not change the accepted acquisition
or analysis defaults. No laboratory data are used.

## Reproduction

From the repository root after installing the test extra:

~~~powershell
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m dshi_lab.stress --output outputs/stress --repeats 30 --coverage-trials 24 --bootstrap-repeats 79 --reliability-trials 320
~~~

The benchmark is computationally intensive; the five new tests exercise the
core functionality without the full Monte Carlo sweep. The stress result JSON
includes individual attempts, failures, case configurations, and dependency
versions. It is saved atomically after each completed case. Use a new output
directory to avoid overwriting a previous run. Use the documented seed ranges
and trial counts to reproduce this study; seeds repeat across stress cases
for paired comparisons.

## Instrument stress

Baseline: 20 MS/s, 6 MHz center, 176 kHz RF white-phase-diffusion component,
5 ms record, 0.5 ms Hann Welch segment (50% overlap), nominal additive
voltage-domain SNR 20 dB, fixed +/-1 MHz fitting band. Gamma estimator.
The simulation includes independent phase increments; optional colored noise
is a stationary Ornstein-Uhlenbeck frequency process with specified RMS
and correlation time, integrated to phase. This is not a universal 1/f
noise model. The detector proxy is a fourth-order digital Butterworth
low-pass acting on the signal plus additive noise. This is not a measured
photodetector transfer function or analog anti-aliasing calibration. The ADC
is an ideal symmetric endpoint quantizer, not a specific instrument model.
Clipped fraction uses known pre-quantization voltages; endpoint fraction
does not uniquely imply clipping in real data.

Thirty trials per case, seeds 406000--406029. Of 360 attempted fits, 359
passed the native-resolution criterion. The successful widths alone do not
establish valid model assumptions.

| Case | Resolved / attempted | Median fitted RF width (kHz) |
|---|---:|---:|
| Reference | 29/30 | 176.92 |
| Colored 20 kHz RMS, 50 us | 30/30 | 179.52 |
| Colored 100 kHz RMS, 50 us | 30/30 | 214.55 |
| Colored 100 kHz RMS, 0.5 us | 30/30 | 206.52 |
| Detector cutoff 9 MHz | 30/30 | 177.12 |
| Detector cutoff 6 MHz | 30/30 | 165.85 |
| Detector cutoff 4 MHz | 30/30 | 322.25 |
| Ideal 8-bit ADC | 30/30 | 177.13 |
| Ideal 4-bit ADC | 30/30 | 176.62 |
| Ideal 2-bit ADC | 30/30 | 176.38 |
| Clipped 8-bit ADC (0.55 V rails) | 30/30 | 176.79 |
| Combined colored noise, 4 MHz cutoff, 4-bit ADC | 30/30 | 534.51 |

For the clipping case the median known clipped fraction was 62.73%; the
median endpoint fraction was 62.91%. Plausible fitted widths despite severe
clipping are not a validation of clipped data. Colored cases have no
single-Lorentzian ground truth; no width bias relative to that model is
reported. The input white component is not necessarily the width of the
output of the measurement chain.

Exact analytic Voigt profiles, with Lorentzian component FWHM 176 kHz,
Gaussian sigma 0, 20, 50, 100, 200 kHz, 2 kHz sampling grid and constant
background, were also fit using both estimators. Numerical half-power
crossings define actual Voigt widths. At sigma=100 kHz the true Voigt
FWHM is 343.38 kHz, Gamma Lorentzian fit 250.13 kHz, LS 307.71 kHz. This
demonstrates model mismatch even without spectral noise. Neither fit is
a Voigt linewidth estimator.

## Conditional single-trace interval

The bootstrap function is an explicit opt-in Python API for Hann Welch,
50% overlap, no zero padding, fixed search band and Gamma fit. It assumes
stationary white-frequency phase diffusion, flat response and additive white
Gaussian voltage noise, with no clipping. The fitted excess Lorentzian area
pi*A*Gamma/2 estimates voltage mean square and the fitted one-sided floor
B gives white-noise variance B*fs/2. Finite sampling, model misspecification,
and poorly constrained background can bias these plug-in estimates.

It generates new real time-domain records at the observed sample rate and
duration, preserving spectral estimation and fitting settings. For each
successful bootstrap fit it records r=log(Gamma*/Gamma_hat). If at least
95% of draws succeed, the interval is
[Gamma_hat*exp(-quantile(r,0.975)), Gamma_hat*exp(-quantile(r,0.025))]
for nominal 95% confidence. Otherwise interval endpoints are null. This is
a model-conditional statistical interval, not a general instrument
uncertainty, short-delay estimator, or calibrated optical linewidth interval.

Independent outer seeds 407000--407023 and 79 bootstrap draws per trace
starting from RNG seeds 408000--408023 were tested in two stationary cases:
reference 176 kHz and narrow 10 kHz (20 ms record, 2 ms segments).
All 48 observed fits produced intervals, and 24/24 intervals contained
the true RF width in each case. 3791 of 3792 bootstrap draws succeeded.
Median interval half-widths relative to truth were 4.21% and 6.78%.
These small outer sample sizes do not establish nominal 95% coverage or
coverage under non-Lorentzian or hardware-impaired conditions. No default
CLI uncertainty output is added.

Example for an approved local waveform:

~~~python
from dshi_lab.waveform import load_csv
from dshi_lab.stress import bootstrap_interval

wave = load_csv("private_data/waveform.csv")
interval = bootstrap_interval(
    wave.time_s, wave.voltage_v,
    center_hz=80e6, search_half_span_hz=1e6,
    segment_samples=125000, repeats=199, seed=42,
)
~~~

Only use after checking the model assumptions independently. The 80 MHz
example above is usage syntax, not a validated confidence interval at that
particular acquisition rate or hardware setting.

## Held-out reliability

A separate fixed-band reference benchmark used seeds 409000--409319.
Resolution-qualified success: 320/320; one-sided exact 95% lower bound
99.0682%. Within +/-5% of known RF truth, counting every failed attempt as
not accurate: 312/320, lower bound 95.5345%. The 320-trial result is for one
fixed configuration and independent seeds, not all settings. The 30-trial
reference stress case also had a failed fit. Do not generalize the bound
to real measurements, adaptive fitting, all noise regimes, or arbitrary
linewidth accuracy. Do not selectively combine cohorts or claim universal
99% measurement reliability.

## Acceptance and release scope

Five new targeted tests passed on a local reconstruction of the relevant
spectral and fitting routines; the stress and test file blob hashes match
the committed files. Full checkout tests and numerical reproduction in
the user's Windows environment are pending. Total expected automated tests:
58. Live LeCroy acquisition, calibrated voltage/frequency/linewidth reference
tests, hardware response, short-delay retrieval, general non-Lorentzian
line-shape fitting and general single-measurement uncertainty remain outside
the validated scope. These are not promised capabilities of the initial
software release. See hardware_acceptance.md for physical acceptance.

Use this software as a research-grade development prototype for documented
long-delay Lorentzian RF beat analysis, with explicit optical conversion
assumptions. Release requires human review of numerical methods, source and
results, contributor permissions, license and repository-history hygiene.
