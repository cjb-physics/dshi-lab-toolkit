# Spectral analysis (Step 04)

The input is a real, uniformly sampled voltage waveform. We remove the mean of each segment, multiply by a periodic window, and compute the one-sided voltage PSD in V²/Hz. For a segment of length M with window w and sample rate fs, the two-sided density is |FFT(w*(v-mean(v)))|²/(fs*sum(w²)); positive-frequency interior bins are doubled (not DC or Nyquist when present). Welch averages complete segment PSDs arithmetically. This is voltage PSD, not absolute electrical power in watts unless the load impedance is known.

## Configuration

- method='welch': choose segment_samples; default 50% overlap. Shorter segments trade resolution for averaging.
- method='periodogram': uses the entire record; no overlap. Omit segment_samples or set it to the record length.
- Windows: boxcar, hann (default), hamming, blackman, flattop.
- nfft=None defaults to segment length. Larger values zero-pad; they interpolate the frequency grid rather than resolve narrower features.

The CSV spectrum remains linear; the second figure uses relative dB for display only. The third figure fits the linear density. Existing example figures are unchanged.

## Diagnostics

Grid spacing = fs/nfft; native segment spacing = fs/M. Equivalent noise bandwidth (ENBW) = fs*sum(w²)/sum(w)²; this characterizes integrated noise bandwidth, not an exact two-tone resolution criterion. Hann ENBW is 1.5 native bins. Segment duration is M/fs and record duration is N/fs (the first-to-last timestamp span is (N-1)/fs).

The discrete sum of the one-sided PSD times grid spacing is compared with the arithmetic mean of sum(w²*(v-mean(v))²)/sum(w²) over the same segments. This Parseval check is exact up to numerical rounding. It is not generally equal to unweighted AC variance for a finite, windowed record. Welch discards any incomplete trailing segment; metadata reports used samples and segment count (overlapped segments are not independent).

The fit reports heuristic flags when FWHM is less than five times the larger of native spacing and ENBW, when Welch uses fewer than four segments, when a trailing portion is unused, or when the Parseval relative error exceeds 1e-8. Zero power uses absolute error zero when exact. These are not calibrated acceptance thresholds or uncertainty estimates. A fit can fail altogether if the beat band is invalid or unresolved. No deconvolution, anti-aliasing assurance, or finite-delay linewidth correction is provided. The existing Lorentzian fit is still preliminary; the next step addresses linewidth estimation and uncertainty.
