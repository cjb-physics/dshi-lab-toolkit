"""Synthetic instrument and model stress tests; conditional RF-width bootstrap."""
from dataclasses import dataclass, asdict, replace
from pathlib import Path
import argparse
import json
import platform
import numpy as np
import scipy
from scipy.signal import butter, sosfilt, lfilter
from scipy.stats import beta
from scipy.special import voigt_profile
from scipy.optimize import brentq
from .spectral import estimate_spectrum
from .characterization import fit_power


@dataclass(frozen=True)
class StressCase:
    name: str = 'reference'
    fs: float = 20e6
    center: float = 6e6
    width: float = 176e3
    duration: float = .005
    segment: float = .0005
    snr_db: float = 20.
    colored_rms_hz: float = 0.
    colored_tau_s: float = 50e-6
    cutoff_hz: float | None = None
    bits: int | None = None
    rail_v: float = 1.5


def cases():
    b=StressCase()
    return [b, replace(b,name='colored_weak',colored_rms_hz=20e3),
        replace(b,name='colored_strong',colored_rms_hz=100e3),
        replace(b,name='colored_fast',colored_rms_hz=100e3,colored_tau_s=.5e-6),
        replace(b,name='bandwidth_flat',cutoff_hz=9e6),
        replace(b,name='bandwidth_edge',cutoff_hz=6e6),
        replace(b,name='bandwidth_below',cutoff_hz=4e6),
        replace(b,name='adc_8bit',bits=8),replace(b,name='adc_4bit',bits=4),
        replace(b,name='adc_2bit',bits=2),replace(b,name='clipped',bits=8,rail_v=.55),
        replace(b,name='combined',colored_rms_hz=100e3,cutoff_hz=4e6,bits=4)]


def digitize(v, bits, rail_v):
    """Ideal symmetric endpoint quantizer; report pre-clip and endpoint fractions."""
    v=np.asarray(v,float)
    if not isinstance(bits,int) or not 2<=bits<=24 or not np.isfinite(rail_v) or rail_v<=0 or v.size==0 or not np.isfinite(v).all():
        raise ValueError('Invalid ADC settings or waveform.')
    levels=2**bits-1
    codes=np.rint((np.clip(v,-rail_v,rail_v)/rail_v+1)*levels/2)
    return rail_v*(2*codes/levels-1), {'clipped_fraction':float(np.mean(abs(v)>rail_v)),
        'endpoint_fraction':float(np.mean((codes==0)|(codes==levels))), 'adc_step_v':2*rail_v/levels}


def simulate(case, seed, *, amplitude=1., noise_std=None):
    """Phase diffusion plus optional stationary OU frequency noise and ADC chain.

    The colored cases are not assigned a single-Lorentzian ground truth.
    The detector is a digital causal low-pass proxy, not a measured response.
    """
    rng=np.random.default_rng(seed)
    n=round(case.fs*case.duration); warm=256
    t=np.arange(n+warm)/case.fs
    phase=rng.uniform(0,2*np.pi)+np.cumsum(rng.normal(0,np.sqrt(2*np.pi*case.width/case.fs),len(t)))
    if case.colored_rms_hz:
        a=np.exp(-1/(case.fs*case.colored_tau_s)); s=case.colored_rms_hz*np.sqrt(1-a*a)
        nu,_=lfilter([1],[1,-a],rng.normal(0,s,len(t)),zi=[a*rng.normal(0,case.colored_rms_hz)])
        phase+=2*np.pi*np.cumsum(nu)/case.fs
    if noise_std is None: noise_std=amplitude/np.sqrt(2*10**(case.snr_db/10))
    v=amplitude*np.cos(2*np.pi*case.center*t+phase)+rng.normal(0,noise_std,len(t))
    if case.cutoff_hz is not None:
        v=sosfilt(butter(4,case.cutoff_hz,fs=case.fs,output='sos'),v)
    v=v[warm:]; adc={}
    if case.bits is not None: v,adc=digitize(v,case.bits,case.rail_v)
    return np.arange(n)/case.fs,v,adc


def measure(t,v,*,center_hz,search_half_span_hz,segment_samples):
    """Same fixed search band for the observed trace and all bootstrap draws."""
    f,p,d=estimate_spectrum(t,v,segment_samples=segment_samples)
    fit=fit_power(f,p,expected_center_hz=center_hz,half_span_hz=search_half_span_hz)
    if fit.beat_fwhm_hz<5*max(d.enbw_hz,d.native_bin_spacing_hz):
        raise ValueError('Width fails the native-resolution heuristic.')
    return fit


def bootstrap_interval(t,v,*,center_hz,search_half_span_hz,segment_samples,repeats=199,seed=0,confidence=.95):
    """Parametric log-ratio interval for a single RF fit under a narrow model.

    Assumes stationary white-frequency phase diffusion, flat gain, additive
    Gaussian white voltage noise, real uniform sampling and no clipping.
    Refits time-domain simulations with the original Welch settings. Does not
    cover instrument calibration, model discrepancy, or optical conversion.
    """
    if not isinstance(repeats,int) or repeats<39 or not 0<confidence<1:
        raise ValueError('Require >=39 bootstrap repeats and valid confidence.')
    t,v=np.asarray(t,float),np.asarray(v,float)
    fit=measure(t,v,center_hz=center_hz,search_half_span_hz=search_half_span_hz,segment_samples=segment_samples)
    fs=float(1/np.median(np.diff(t)))
    amp=float(np.sqrt(np.pi*fit.peak_above_floor_v2_per_hz*fit.beat_fwhm_hz))
    noise=float(np.sqrt(fit.floor_v2_per_hz*fs/2))
    c=StressCase(fs=fs,center=fit.center_hz,width=fit.beat_fwhm_hz,duration=len(t)/fs)
    rng=np.random.default_rng(seed); draws=[]
    for key in rng.integers(0,2**63-1,size=repeats):
        x,y,_=simulate(c,int(key),amplitude=amp,noise_std=noise)
        try:
            q=measure(x,y,center_hz=center_hz,search_half_span_hz=search_half_span_hz,segment_samples=segment_samples)
            draws.append(float(np.log(q.beat_fwhm_hz/fit.beat_fwhm_hz)))
        except (ValueError,RuntimeError): pass
    out=dict(estimate_hz=fit.beat_fwhm_hz,attempts=repeats,successful=len(draws),confidence=confidence,
        lower_hz=None,upper_hz=None,fitted_noise_std_v=noise,fitted_amplitude_v=amp,
        status='insufficient_bootstrap_success',model='white_phase_diffusion_flat_gain_white_voltage_noise')
    if len(draws)>=.95*repeats:
        lo,hi=np.quantile(draws,[(1-confidence)/2,(1+confidence)/2])
        out.update(lower_hz=float(fit.beat_fwhm_hz*np.exp(-hi)),upper_hz=float(fit.beat_fwhm_hz*np.exp(-lo)),status='model_conditional')
    return out


def voigt_cases():
    """Noiseless Voigt PSD fits; compare to the actual profile half-power width."""
    width=176e3; center=6e6; f=np.arange(4e6,8e6+1,2000.)
    rows=[]
    for sigma in (0.,20e3,50e3,100e3,200e3):
        peak=voigt_profile(0,sigma,width/2)
        true=2*brentq(lambda x:voigt_profile(x,sigma,width/2)-peak/2,0,2e6)
        p=voigt_profile(f-center,sigma,width/2)/peak+.01
        for est in ('gamma','least_squares'):
            fit=fit_power(f,p,expected_center_hz=center,half_span_hz=1e6,estimator=est)
            rows.append(dict(gaussian_sigma_hz=sigma,lorentzian_component_hz=width,
                true_voigt_fwhm_hz=float(true),estimator=est,fit_hz=fit.beat_fwhm_hz,
                relative_error_vs_voigt=float(fit.beat_fwhm_hz/true-1)))
    return rows


def lower_bound(success,total):
    return float(beta.ppf(.05,success,total-success+1)) if success else 0.


def run(output, repeats=30, coverage_trials=30, bootstrap_repeats=99, reliability_trials=320):
    """Save each completed case; coverage counts missing intervals explicitly."""
    if min(repeats,coverage_trials,reliability_trials)<2: raise ValueError('Need at least two trials.')
    out=Path(output); out.mkdir(parents=True,exist_ok=True)
    result={'software':dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
        'search_half_span_hz':1e6,'seed_protocol':'stress 406000+, coverage 407000+, bootstrap 408000+, reliability 409000+',
        'stress':{},'coverage':{},'reliability':{},'analytic_voigt':voigt_cases()}
    def save():
        tmp=out/'stress_results.tmp'; tmp.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n'); tmp.replace(out/'stress_results.json')
    for case in cases():
        rows=[]
        for seed in range(406000,406000+repeats):
            t,v,adc=simulate(case,seed); row=dict(seed=seed,fit_hz=None,error=None,**adc)
            try: row['fit_hz']=measure(t,v,center_hz=case.center,search_half_span_hz=1e6,segment_samples=round(case.fs*case.segment)).beat_fwhm_hz
            except (ValueError,RuntimeError) as exc: row['error']=str(exc)
            rows.append(row)
        widths=np.array([r['fit_hz'] for r in rows if r['fit_hz'] is not None]); e=widths/case.width-1
        result['stress'][case.name]=dict(config=asdict(case),rows=rows,success=len(widths),n=repeats,
            median_hz=float(np.median(widths)) if len(widths) else None,
            bias_vs_input_white_component=float(e.mean()) if len(e) and not case.colored_rms_hz else None,
            rmse_vs_input_white_component=float(np.sqrt(np.mean(e*e))) if len(e) and not case.colored_rms_hz else None)
        save(); print(case.name,len(widths),flush=True)
    for case in (StressCase(),replace(StressCase(),name='narrow',width=10e3,duration=.02,segment=.002)):
        rows=[]
        for seed in range(407000,407000+coverage_trials):
            t,v,_=simulate(case,seed)
            try: row=bootstrap_interval(t,v,center_hz=case.center,search_half_span_hz=1e6,segment_samples=round(case.fs*case.segment),repeats=bootstrap_repeats,seed=seed+1000)
            except (ValueError,RuntimeError) as exc: row=dict(status='observed_fit_failed',error=str(exc),lower_hz=None,upper_hz=None)
            row['seed']=seed; rows.append(row)
        valid=[r for r in rows if r['lower_hz'] is not None]
        covered=sum(r['lower_hz']<=case.width<=r['upper_hz'] for r in valid)
        result['coverage'][case.name]=dict(config=asdict(case),rows=rows,n=coverage_trials,intervals=len(valid),covered=covered,
            median_relative_halfwidth=float(np.median([(r['upper_hz']-r['lower_hz'])/(2*case.width) for r in valid])) if valid else None)
        save(); print('coverage',case.name,covered,len(valid),flush=True)
    case=StressCase(); rows=[]
    for seed in range(409000,409000+reliability_trials):
        t,v,_=simulate(case,seed); row=dict(seed=seed,fit_hz=None,error=None)
        try: row['fit_hz']=measure(t,v,center_hz=case.center,search_half_span_hz=1e6,segment_samples=round(case.fs*case.segment)).beat_fwhm_hz
        except (ValueError,RuntimeError) as exc: row['error']=str(exc)
        rows.append(row)
    good=sum(r['fit_hz'] is not None for r in rows)
    accurate=sum(r['fit_hz'] is not None and abs(r['fit_hz']/case.width-1)<=.05 for r in rows)
    result['reliability']=dict(config=asdict(case),rows=rows,n=reliability_trials,qualified=good,within_5pct=accurate,
        qualified_lower95=lower_bound(good,reliability_trials),accuracy_lower95=lower_bound(accurate,reliability_trials))
    save(); print('reliability',good,accurate,reliability_trials,flush=True)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--output',default='outputs/stress'); p.add_argument('--repeats',type=int,default=30); p.add_argument('--coverage-trials',type=int,default=30); p.add_argument('--bootstrap-repeats',type=int,default=99); p.add_argument('--reliability-trials',type=int,default=320)
    a=p.parse_args(); run(a.output,a.repeats,a.coverage_trials,a.bootstrap_repeats,a.reliability_trials)


if __name__=='__main__': main()
