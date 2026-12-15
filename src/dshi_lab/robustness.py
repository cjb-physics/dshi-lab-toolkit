"""Optional data-driven fit selection and explicit physics/statistical diagnostics."""
import numpy as np
from scipy.stats import t as student_t, beta
from .analysis import lorentzian
from .characterization import fit_power


def adaptive_fit(f, p, *, expected_center_hz, search_half_span_hz, estimator='gamma',
                 assume_long_delay_lorentzian=False):
    """Fit a broad user-defined RF search band, then select a span from its fit.

    The search band is an instrument/experiment constraint, not a known linewidth.
    No claim of automatic peak identification or model validity is made.
    """
    first = fit_power(f, p, expected_center_hz=expected_center_hz,
                      half_span_hz=search_half_span_hz, estimator=estimator)
    room = search_half_span_hz-abs(first.center_hz-expected_center_hz)
    span = min(6*first.beat_fwhm_hz, .8*room)
    if span < 2*first.beat_fwhm_hz:
        raise ValueError('Search band too narrow for a data-driven fit.')
    fit = fit_power(f, p, expected_center_hz=first.center_hz, half_span_hz=span,
                    estimator=estimator, assume_long_delay_lorentzian=assume_long_delay_lorentzian)
    return fit, {'search_half_span_hz':float(search_half_span_hz),
                 'pilot_width_hz':first.beat_fwhm_hz, 'fit_center_hz':first.center_hz,
                 'fit_half_span_hz':float(span), 'span_limited':bool(span<6*first.beat_fwhm_hz)}


def shape_score(f, p, fit):
    """RMS fractional aggregate residual in 16 groups over +/- two fitted widths.

    Descriptive only; a threshold needs validation for the acquisition regime.
    """
    f,p=np.asarray(f),np.asarray(p)
    x=(f-fit.center_hz)/fit.beat_fwhm_hz
    mu=lorentzian(f,fit.center_hz,fit.beat_fwhm_hz,
                  fit.peak_above_floor_v2_per_hz,fit.floor_v2_per_hz)
    ratios=[]
    for l in np.linspace(-2,2,17)[:-1]:
        m=(x>=l)&(x<l+.25)
        if m.sum()<2 or mu[m].sum()<=0:
            return None
        ratios.append((p[m].sum()-mu[m].sum())/mu[m].sum())
    return float(np.sqrt(np.mean(np.square(ratios))))


def independent_mean_interval(values, confidence=.95):
    """Student-t interval for mean of independent, approximately normal acquisitions.

    Not an interval for one fit, and does not account for systematic bias.
    """
    a=np.asarray(values,float)
    if a.ndim!=1 or len(a)<2 or not np.isfinite(a).all() or not 0<confidence<1:
        raise ValueError('Need at least two finite independent estimates and valid confidence.')
    mean=float(a.mean()); sd=float(a.std(ddof=1))
    half=float(student_t.ppf((1+confidence)/2,len(a)-1)*sd/np.sqrt(len(a)))
    return {'n':len(a),'mean':mean,'sd':sd,'lower':mean-half,'upper':mean+half,'confidence':confidence}


def success_lower_bound(success, total, confidence=.95):
    """One-sided exact Clopper-Pearson lower bound, independent Bernoulli trials."""
    if not isinstance(success,int) or not isinstance(total,int) or not 0<=success<=total or total<1 or not 0<confidence<1:
        raise ValueError('Invalid counts or confidence.')
    return float(beta.ppf(1-confidence,success,total-success+1)) if success else 0.


def delay_diagnostics(delay_s, minimum_optical_fwhm_hz):
    """White-frequency-noise model check from an independent linewidth lower bound.

    Require six coherence times as a conservative heuristic, not a proof.
    """
    if not np.isfinite([delay_s,minimum_optical_fwhm_hz]).all() or min(delay_s,minimum_optical_fwhm_hz)<=0:
        raise ValueError('Delay and independent minimum optical FWHM must be positive.')
    ratio=float(np.pi*minimum_optical_fwhm_hz*delay_s)
    return {'delay_s':float(delay_s),'minimum_optical_fwhm_hz':float(minimum_optical_fwhm_hz),
            'minimum_delay_over_coherence_time':ratio,'maximum_coherent_fraction':float(np.exp(-2*ratio)),
            'passes_delay_heuristic':ratio>=6}


def delayed_beat(*, fs, duration_s, center_hz, optical_fwhm_hz, delay_s, seed, snr_db=20):
    """Simulate one laser's delayed phase difference, not two independent lasers.

    Returns time, real RF voltage, complex unit phasor, realized grid delay.
    """
    if not np.isfinite([fs,duration_s,center_hz,optical_fwhm_hz,delay_s,snr_db]).all() or not (0<center_hz<fs/2 and min(duration_s,optical_fwhm_hz,delay_s)>0):
        raise ValueError('Invalid finite-delay settings.')
    n=int(round(fs*duration_s)); m=int(round(fs*delay_s))
    if n<8 or m<1:
        raise ValueError('Record or delay not resolved in samples.')
    rng=np.random.default_rng(seed)
    phi=np.r_[0.,np.cumsum(rng.normal(0,np.sqrt(2*np.pi*optical_fwhm_hz/fs),n+m-1))]
    z=np.exp(1j*(phi[m:m+n]-phi[:n]))
    t=np.arange(n)/fs
    v=np.real(z*np.exp(2j*np.pi*center_hz*t))+rng.normal(0,np.sqrt(.5*10**(-snr_db/10)),n)
    return t,v,z,m/fs
