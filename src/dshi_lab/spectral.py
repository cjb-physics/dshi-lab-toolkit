"""One-sided voltage PSD and explicit spectral resolution diagnostics."""
from dataclasses import asdict, dataclass
from numbers import Integral
import numpy as np
from scipy.signal import get_window, welch


@dataclass(frozen=True)
class SpectralDiagnostics:
    method: str
    window: str
    sample_rate_hz: float
    sample_count: int
    record_duration_s: float
    segment_samples: int
    segment_duration_s: float
    overlap_samples: int
    segment_count: int
    used_samples: int
    nfft: int
    bin_spacing_hz: float
    native_bin_spacing_hz: float
    enbw_hz: float
    integrated_psd_v2: float
    window_weighted_ac_power_v2: float
    parseval_relative_error: float

    def as_dict(self):
        return asdict(self)


def estimate_spectrum(time_s, voltage_v, *, method='welch', segment_samples=None,
                      window='hann', overlap_samples=None, nfft=None):
    """Return (frequency Hz, PSD V²/Hz, diagnostics); real, uniform samples.

    Mean removal is per segment. Welch uses arithmetic averaging of complete
    segments only. Periodogram uses the entire record, without overlap.
    Zero padding changes the grid, not the native resolution or ENBW.
    """
    t, v = np.asarray(time_s, float), np.asarray(voltage_v, float)
    if t.ndim != 1 or t.shape != v.shape or t.size < 8:
        raise ValueError('Expected equal-length 1D time and voltage arrays.')
    if not (np.isfinite(t).all() and np.isfinite(v).all()):
        raise ValueError('Time and voltage must be finite.')
    dt = np.diff(t)
    d = float(np.median(dt))
    if d <= 0 or not np.allclose(dt, d, rtol=1e-5, atol=0):
        raise ValueError('Samples must have strictly increasing, uniform timestamps.')
    fs = 1/d
    if method not in ('welch', 'periodogram'):
        raise ValueError('method must be welch or periodogram.')
    if window not in ('boxcar', 'hann', 'hamming', 'blackman', 'flattop'):
        raise ValueError('Unsupported window.')
    if method == 'periodogram':
        if segment_samples is not None and segment_samples != t.size:
            raise ValueError('Periodogram requires the full record.')
        if overlap_samples not in (None, 0):
            raise ValueError('Periodogram does not use overlap.')
        segment_samples, overlap_samples = t.size, 0
    elif segment_samples is None:
        raise ValueError('Welch requires segment_samples.')
    if not isinstance(segment_samples, Integral) or not 8 <= segment_samples <= t.size:
        raise ValueError('segment_samples must be an integer between 8 and record length.')
    m = int(segment_samples)
    overlap = m//2 if overlap_samples is None else overlap_samples
    if not isinstance(overlap, Integral) or not 0 <= overlap < m:
        raise ValueError('overlap_samples must be an integer in [0, segment_samples).')
    overlap = int(overlap)
    nfft = m if nfft is None else nfft
    if not isinstance(nfft, Integral) or nfft < m:
        raise ValueError('nfft must be an integer >= segment_samples.')
    nfft = int(nfft)
    w = get_window(window, m, fftbins=True)
    w2 = w*w
    norm = float(w2.sum())
    step = m-overlap
    count = 1+(t.size-m)//step
    used = m+(count-1)*step
    f, p = welch(v, fs=fs, window=w, nperseg=m, noverlap=overlap,
                 nfft=nfft, detrend='constant', scaling='density',
                 return_onesided=True, average='mean')
    # Parseval reference: exact window-weighted, detrended segment mean square.
    ref = 0.0
    for start in range(0, used-m+1, step):
        seg = v[start:start+m]
        ref += float(np.sum(w2*(seg-seg.mean())**2))/norm
    ref /= count
    integrated = float(p.sum()*fs/nfft)
    error = abs(integrated-ref)/ref if ref > 0 else abs(integrated)
    if not np.isfinite(p).all() or not np.isfinite([ref, integrated, error]).all():
        raise ValueError('Nonfinite spectral power; check waveform scaling.')
    diag = SpectralDiagnostics(method, window, fs, int(t.size), t.size/fs, m,
        m/fs, overlap, count, used, nfft, fs/nfft, fs/m,
        fs*norm/float(w.sum()**2), integrated, ref, error)
    return f, p, diag


def resolution_flags(diagnostics, *, beat_fwhm_hz):
    """Conservative heuristic flags, not calibrated uncertainty bounds."""
    if not np.isfinite(beat_fwhm_hz) or beat_fwhm_hz <= 0:
        raise ValueError('Beat FWHM must be positive and finite.')
    flags = []
    if beat_fwhm_hz < 5*max(diagnostics.enbw_hz, diagnostics.native_bin_spacing_hz):
        flags.append('linewidth_near_spectral_resolution')
    if diagnostics.method == 'welch' and diagnostics.segment_count < 4:
        flags.append('few_welch_segments')
    if diagnostics.used_samples < diagnostics.sample_count:
        flags.append('unused_tail_samples')
    if diagnostics.parseval_relative_error > 1e-8:
        flags.append('parseval_mismatch')
    return flags
