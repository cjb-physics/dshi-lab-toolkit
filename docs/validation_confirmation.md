# Step 06B: confirmation and scope of claims

Version 0.5.1 extends the pilot without changing existing synthetic figures or private experimental files. It adds optional data-driven span selection, descriptive shape score, repeated-acquisition confidence interval and exact fit-success bound helpers, and a finite-delay model/check.

## Adaptive fitting and repeated-acquisition uncertainty

Use --adaptive-span with --half-span-hz to specify a broad experiment-defined RF search band, not a known linewidth. A preliminary fit in that band chooses the new center and half-span min(6*pilot_width, 0.8*remaining_room). It rejects bands that cannot cover at least two pilot widths on either side. It is not blind peak detection and cannot guarantee a correct model. The original manual fit remains available. JSON records the requested and selected bands.

The independent_mean_interval helper computes a Student-t interval for the mean of independent, approximately normally distributed fit estimates. It does not provide an interval for a single fit or include systematic bias, instrument error, optical model error, or correlated observations. The existing disjoint-block scatter remains descriptive. A conditional interval on the mean of five independent synthetic acquisitions was tested against known RF truth; a group containing a failed or unresolved fit was excluded and counted explicitly. The success_lower_bound helper uses a one-sided exact Clopper-Pearson 95% lower confidence bound for independent Bernoulli trials. Resolution-qualified success is not identical to accuracy or model validity.

## Independent confirmation

Reproduce from the installed environment: python examples/confirm_validation.py --output outputs/confirmation

The script uses a fixed +/- 2 MHz search around the known AOM/nominal RF frequency for all cases, not the true linewidth. It uses the same 20 MS/s, 6 MHz RF, 5 ms / 0.5 ms Hann Welch baseline and 20 dB time-domain SNR as the pilot. Narrow-resolved uses 20 ms / 2 ms segments. Training seeds are 303000--303079 (baseline) and 303100--303179 (narrow). Held-out stationary and stress trials start at 304000; finite-delay trials start at 305000. Seeds are reused across some cases, but not between training and holdout or pilot and confirmation; within-case realizations are independent by construction. There are 160 training realizations and 680 confirmation fits across eight cases. The JSON records all rows and software versions; use distinct output directories. It saves after each case, and running the entire script again overwrites the selected file.

| Held-out configuration | Resolution-qualified fits | 95% lower bound | Bias | Scatter | RMSE |
|---|---:|---:|---:|---:|---:|
| 176 kHz baseline | 319/320 | 98.53% | -0.08% | 2.23% | 2.23% |
| 10 kHz narrow-resolved | 120/120 | 97.53% | -1.80% | 4.01% | 4.38% |

Nominal 95% repeated-acquisition mean interval coverage: 60/63 complete groups (95.24%) for baseline, with one incomplete group out of 64; 22/24 (91.67%) for narrow-resolved. These small group counts and nonzero biases do not establish exact coverage. Neither configuration establishes 99% resolution-qualified reliability at 95% confidence.

The descriptive shape score is RMS fractional aggregate residual across 16 groups spanning +/- two fitted widths. A 95th-percentile training threshold of 0.08529 flagged 8/319 valid baseline fits, 49/59 evaluable drift fits (one failed), and 60/60 doublet fits. The same threshold flagged 110/120 valid narrow cases. A separately trained narrow threshold (0.16818) flagged 9/120. Thus the score is reported but no universal automatic rejection threshold is installed. Model validity still requires residual inspection and knowledge of acquisition conditions.

## Finite-delay white-frequency-noise simulation

For optical Lorentzian FWHM Delta and optical coherence time 1/(pi*Delta), generate one Wiener laser phase with increment variance 2*pi*Delta/fs. Form z(t) = exp(i*(phi(t)-phi(t-tau))) and the real AOM-shifted beat. Its ideal autocorrelation is exp(-2*pi*Delta*min(|u|,tau)), with asymptotic coherent power fraction exp(-2*pi*Delta*tau). The sampled delay is rounded to the grid and recorded. The long-delay continuous spectral limit has RF FWHM 2*Delta. This model excludes technical colored noise, amplitude fluctuations, fiber noise, instrument response and non-Lorentzian optical spectra. See Fang et al., Applied Optics 61, 3761 (2022), doi:10.1364/AO.455130, and doi:10.3390/mi13081311.

Thirty realizations per nominal delay/coherence ratio at 88 kHz optical linewidth:

| Delay / coherence time | Expected coherent power fraction (realized delay) | Mean sample coherent fraction | Resolved ordinary Lorentzian fits | Median RF fitted FWHM |
|---|---:|---:|---:|---:|
| 0.1 | 0.82405 | 0.82421 | 0/30 | unavailable |
| 1 | 0.13663 | 0.13744 | 0/30 | unavailable |
| 3 | 0.002481 | 0.003198 | 29/30 | 174.11 kHz |
| 6 | 0.00000615 | 0.000569 | 30/30 | 174.32 kHz |

Finite-sample mean phasor power has a positive sampling contribution even when theoretical coherence is negligible. Values for the ordinary Lorentzian fits at finite delay are effective widths, not independently recovered optical truth. This is a test of applicability, not a short-delay linewidth retrieval algorithm.

Optional --delay-s and --minimum-optical-fwhm-hz must be supplied together. The latter must be an independently justified lower bound, NOT a fitted half-width or manufacturer maximum specification. The model check requires at least six coherence times as a conservative heuristic and suppresses optical conversion when supplied evidence fails. Existing explicit --long-delay-lorentzian opt-in still works without metadata but now flags delay_not_independently_verified. Passing the heuristic is insufficient to establish Lorentzian physics. No new unconditional optical conversion is introduced.

## Remaining physical validation

The software is not instrument-certified. Follow docs/hardware_acceptance.md with a real scope, calibrated sources and permission to retain traces. Short-delay retrieval is outside current scope; calibrated single-acquisition confidence intervals and instrument/systematic uncertainty remain unimplemented. Claims in this repository must distinguish numerical validation, fit success, model applicability, and hardware acceptance.
