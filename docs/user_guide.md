# User guide

## Install and run the synthetic example

Use Python 3.10+ and an isolated virtual environment as described in the README. On Windows:

~~~powershell
.\.venv\Scripts\python.exe -m pip install -e ".[test,notebook]"
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe examples/run_synthetic.py
~~~

The original demonstration uses least squares. Its synthetic RF FWHM is nominally 176 kHz; finite-record estimates vary. The acquisition demo uses the current Gamma estimator by default.

To launch JupyterLab on Windows, run from the repository root:

~~~powershell
New-Item -ItemType Directory -Force -Path ".\.venv\jupyter-runtime"
$env:JUPYTER_RUNTIME_DIR = (Resolve-Path ".\.venv\jupyter-runtime").Path
.\.venv\Scripts\python.exe -m jupyterlab
~~~

Open examples/acquisition_demo.ipynb and run the cells using MODE="synthetic". Save your working copy in the ignored outputs/ directory (one level below the root so the notebook's ../outputs and ../private_data paths still resolve). Do not save executed outputs into the tracked template. If using a different working directory, adjust paths explicitly.

## Analyze an approved local CSV

Use seconds and volts, with columns time_s,voltage_v and optional raw_adc. Legacy Time(s),Voltage(V),Raw_ADC is accepted. The time axis must be uniformly increasing, with no missing samples, NaNs or infinities. Never commit private data.

~~~powershell
.\.venv\Scripts\python.exe -m dshi_lab.cli analyze private_data/waveform.csv --center-hz 80000000 --half-span-hz 1000000 --segment-samples 125000 --output outputs/run01
~~~

Adapt settings to actual sample rate, record length and RF band. The requested band must lie strictly between DC and Nyquist. Use a distinct output folder per run.

Optional switches: --method periodogram (omit --segment-samples); --window hann, boxcar, hamming, blackman or flattop; --overlap-samples N (Welch only); --nfft N (zero padding, not resolution); --adaptive-span (half-span is broad search region); --estimator gamma or least_squares; --repeatability-blocks 4 (0 disables). Check command help with python -m dshi_lab.cli analyze --help.

## Choose acquisition settings

For Hann windows, native spacing is fs/M and ENBW is 1.5 fs/M, with M samples per segment. RF FWHM/ENBW >= 10 is a starting point, not a universal acceptance rule. For RF FWHM Gamma this suggests segment duration at least 15/Gamma. With 50% overlap, 20 complete segments need 10.5 segment durations. Increasing nfft does not improve native resolution.

For example, 500 MS/s with 125000 samples per segment gives 0.25 ms segments, 4 kHz native spacing and 6 kHz Hann ENBW. A 2 ms record supplies 15 complete segments. Check analog bandwidth, aliasing, gain and clipping independently.

## Interpret the output

metrics.json records settings, RF fit and diagnostics; spectrum.csv contains frequency_hz and psd_v2_per_hz. Three PNGs show a short time-domain excerpt, relative dB PSD and linear fit with residuals. Fitting is performed on linear PSD.

Review RF width, shape, fit-span sensitivity, resolution flags, background constraints, repeatability and raw waveform together. A successful optimizer does not imply a valid physical model. Do not select a fit solely because it returns an expected width. Direct crossing and fitted widths can differ due to noise, smoothing and model mismatch. Null denotes an unavailable/unqualified diagnostic, not zero.

## Optical linewidth

Do not enable optical conversion by default. Supply --long-delay-lorentzian only after independently establishing appropriate physics. If an independently justified conservative lower bound on optical FWHM and differential delay are known, supply --delay-s and --minimum-optical-fwhm-hz together. The six-coherence-time heuristic is conservative, not sufficient alone. Conversion is suppressed when supplied evidence fails and flagged when delay is unverified. Do not use a fitted half-width from the same record as the independent bound.

## Experimental hardware

Install the hardware extra and system VISA/GPIB drivers only when needed:

~~~powershell
.\.venv\Scripts\python.exe -m pip install -e ".[hardware]"
~~~

Read hardware.md and hardware_acceptance.md first. Configure, capture and stop a supported single-shot trace manually; the adapter retrieves the existing trace. Use a new output directory and preserve response.bin, calibrated waveform and metadata privately. No live instrument acceptance has been established.

## Statistical uncertainty

Within-record block scatter is not the standard error of the complete record. For independent repeat acquisitions use independent_mean_interval with appropriate independence/model assumptions. The stress.bootstrap_interval helper is opt-in for a narrow stationary model, not a generally calibrated confidence interval. See validation_stress.md for the exact estimator settings and example API call. No instrument systematic uncertainty is included.
