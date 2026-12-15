"""Linear voltage PSD and Lorentzian fitting; no instrument assumptions."""
from dataclasses import dataclass, asdict
import numpy as np
from .spectral import estimate_spectrum
from scipy.optimize import curve_fit

@dataclass(frozen=True)
class BeatFit:
    center_hz: float
    beat_fwhm_hz: float
    peak_above_floor_v2_per_hz: float
    floor_v2_per_hz: float
    bin_spacing_hz: float
    peak_to_floor_db: float | None
    long_delay_laser_fwhm_hz: float | None
    def as_dict(self):
        return asdict(self)

def spectrum(time_s, voltage_v, *, segment_samples):
    """One-sided Hann-windowed Welch PSD in V²/Hz, 50% overlap."""
    f, p, _ = estimate_spectrum(time_s, voltage_v, segment_samples=segment_samples)
    return f, p

def lorentzian(f, center, width, peak, floor):
    return floor + peak/(1 + 4*((f-center)/width)**2)

def fit_beat(frequency_hz, psd, *, expected_center_hz, half_span_hz,
             assume_long_delay_lorentzian=False):
    """Fit a local linear PSD. Factor of two is explicitly opt-in.

    Unweighted least squares is a preliminary estimator, not a calibrated
    uncertainty model. The user must validate fit span and spectral resolution.
    Peak-to-floor is suppressed if the fitted floor is near the numerical bound.
    """
    f, p = np.asarray(frequency_hz, float), np.asarray(psd, float)
    if f.ndim != 1 or f.shape != p.shape or not np.isfinite(f).all() or not np.isfinite(p).all() or np.any(p<0) or len(f)<10:
        raise ValueError('Invalid frequency or PSD arrays.')
    df = float(np.median(np.diff(f)))
    if df <= 0 or not np.allclose(np.diff(f), df, rtol=1e-5, atol=0):
        raise ValueError('Expected increasing uniform frequency bins.')
    if not np.isfinite(half_span_hz) or half_span_hz <= 0 or not np.isfinite(expected_center_hz):
        raise ValueError('Invalid fit center or span.')
    if expected_center_hz-half_span_hz < f[0] or expected_center_hz+half_span_hz > f[-1]:
        raise ValueError('Fit interval extends beyond available frequency range.')
    mask = np.abs(f-expected_center_hz)<=half_span_hz
    x = (f[mask]-expected_center_hz)/half_span_hz
    y = p[mask]
    if len(x)<12 or np.max(y)<=0 or np.ptp(y)==0:
        raise ValueError('Fit interval contains insufficient spectral information.')
    scale=float(np.max(y)); y=y/scale
    n=max(2,len(x)//10); floor=float(np.median(np.r_[y[:n],y[-n:]]))
    peak=max(float(np.max(y)-floor),1e-6)
    above=np.flatnonzero(y>floor+peak/2)
    width0=max(float(x[above[-1]]-x[above[0]]) if len(above)>1 else 0, 3*df/half_span_hz)
    params,_=curve_fit(lorentzian,x,y,p0=[float(x[np.argmax(y)]),min(width0,1.8),peak,floor],
                       bounds=([-1,df/half_span_hz,0,0],[1,2,np.inf,np.inf]), maxfev=10000)
    center,width,amp,base=params
    if width*half_span_hz < 5*df or abs(center)+width/2>=1 or amp<=0:
        raise ValueError('Fit is unresolved or half-maximum lies outside the fit window.')
    width=float(width*half_span_hz)
    return BeatFit(float(expected_center_hz+center*half_span_hz),width,float(amp*scale),float(base*scale),df,
                   float(10*np.log10(amp/base)) if base>1e-6*amp else None,
                   width/2 if assume_long_delay_lorentzian else None)
