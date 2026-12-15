"""Reproducible synthetic estimator benchmarks (no experimental data)."""
import argparse
import csv
import json
import platform
from dataclasses import asdict, dataclass, replace
from pathlib import Path
import numpy as np
import scipy
from .characterization import fit_power, characterize
from .spectral import estimate_spectrum, resolution_flags


@dataclass(frozen=True)
class Case:
    name: str = 'baseline'
    fs: float = 20e6
    center: float = 6e6
    width: float = 176e3
    duration: float = .005
    segment_duration: float = .0005
    snr_db: float = 20.
    window: str = 'hann'
    method: str = 'welch'
    drift_hz: float = 0.
    doublet_hz: float = 0.

    @property
    def has_truth(self):
        return self.drift_hz == 0 and self.doublet_hz == 0


def cases():
    """Controlled sweeps; scope-rate cases use a separate 2 ms reference."""
    b = Case()
    return ([b] + [replace(b, name=f'width_{w}', width=w*1000) for w in (10,25,50,100,250,500,1000)]
        + [replace(b, name=f'snr_{s}', snr_db=s) for s in (-10,0,10,30)]
        + [replace(b, name=f'duration_{d}', duration=d/1000) for d in (.5,1,2,10)]
        + [replace(b, name=f'segment_{d}', segment_duration=d/1000) for d in (.05,.1,.25,1,2)]
        + [replace(b, name=f'window_{w}', window=w) for w in ('boxcar','hamming','blackman','flattop')]
        + [replace(b, name='periodogram', method='periodogram')]
        + [replace(b, name=f'scope_{fs}', fs=fs*1e6, center=80e6, duration=.002) for fs in (200,250,500)]
        + [replace(b, name='drift', drift_hz=176e3), replace(b, name='doublet', doublet_hz=352e3)]
        + [replace(b, name='narrow_noisy_short', width=25e3, snr_db=0, duration=.001),
           replace(b, name='narrow_resolved', width=10e3, duration=.020, segment_duration=.002)])


def waveform(case, seed):
    """Phase-diffusing RF beat with optional linear drift or equal doublet.

    SNR = nominal signal mean square (A²/2) / white voltage noise variance.
    A stress case has no assigned single-Lorentzian ground truth.
    """
    rng = np.random.default_rng(seed)
    t = np.arange(round(case.fs*case.duration))/case.fs
    def tone(center):
        phase = rng.uniform(0,2*np.pi) + np.cumsum(rng.normal(0,np.sqrt(2*np.pi*case.width/case.fs),len(t)))
        return np.cos(2*np.pi*(center*t + .5*case.drift_hz*(t*t/case.duration-t))+phase)
    if case.doublet_hz:
        v = (tone(case.center-case.doublet_hz/2)+tone(case.center+case.doublet_hz/2))/np.sqrt(2)
    else:
        v = tone(case.center)
    return t, v+rng.normal(0,np.sqrt(.5*10**(-case.snr_db/10)),len(t))


def trial(case, seed):
    t,v = waveform(case,seed)
    f,p,d = estimate_spectrum(t,v,method=case.method,window=case.window,
        segment_samples=round(case.fs*case.segment_duration) if case.method=='welch' else None)
    span = min(max(6*case.width, 60000), .75*min(case.center,case.fs/2-case.center))
    rows=[]
    for est in ('gamma','least_squares'):
        row=dict(case=case.name,seed=seed,estimator=est,truth_hz=case.width if case.has_truth else None,
                 enbw_hz=d.enbw_hz,segments=d.segment_count,parseval_error=d.parseval_relative_error,
                 fit_half_span_hz=span,fit_hz=None,center_error_hz=None,relative_error=None,
                 span_change=None,direct_hz=None,flags='',error='')
        try:
            fit=fit_power(f,p,expected_center_hz=case.center,half_span_hz=span,estimator=est)
            a=characterize(f,p,d,fit,center_hz=case.center,half_span_hz=span,estimator=est)
            row.update(fit_hz=fit.beat_fwhm_hz,center_error_hz=fit.center_hz-case.center,
                relative_error=fit.beat_fwhm_hz/case.width-1 if case.has_truth else None,
                span_change=a['max_fit_span_fractional_change'],
                direct_hz=(a['direct_half_power'] or {}).get('fwhm_hz'),
                flags=';'.join(resolution_flags(d,beat_fwhm_hz=fit.beat_fwhm_hz)+a['quality_flags']))
        except (ValueError,RuntimeError) as exc:
            row['error']=str(exc)
        rows.append(row)
    return rows


def summarize(rows):
    output=[]
    for name,est in sorted({(r['case'],r['estimator']) for r in rows}):
        group=[r for r in rows if (r['case'],r['estimator'])==(name,est)]
        good=[r for r in group if r['fit_hz'] is not None]
        e=np.array([r['relative_error'] for r in good if r['relative_error'] is not None])
        direct=[abs(r['direct_hz']/r['fit_hz']-1) for r in good if r['direct_hz'] is not None]
        spans=[r['span_change'] for r in good]
        flags={flag:sum(flag in r['flags'].split(';') for r in good) for flag in sorted({x for r in good for x in r['flags'].split(';') if x})}
        output.append(dict(case=name,estimator=est,n=len(group),success=len(good),
            bias=float(e.mean()) if e.size else None,scatter=float(e.std(ddof=1)) if e.size>1 else None,
            nrmse=float(np.sqrt(np.mean(e*e))) if e.size else None,
            median_fit_hz=float(np.median([r['fit_hz'] for r in good])) if good else None,
            center_rmse_hz=float(np.sqrt(np.mean([r['center_error_hz']**2 for r in good]))) if good else None,
            median_span_change=float(np.median(spans)) if spans else None,
            median_direct_disagreement=float(np.median(direct)) if direct else None,
            max_parseval=max(r['parseval_error'] for r in group),flag_counts=flags))
    return output


def run(output, repeats=30, selected=None):
    if repeats<2: raise ValueError('Use at least two realizations.')
    chosen=[c for c in cases() if selected is None or c.name in selected]
    if not chosen: raise ValueError('No cases selected.')
    out=Path(output); out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for case in chosen:
        for seed in range(202600,202600+repeats): rows.extend(trial(case,seed))
        print(f'{case.name}: {repeats} realizations',flush=True)
    summary=summarize(rows)
    with (out/'trials.csv').open('w',newline='',encoding='utf-8') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    (out/'config.json').write_text(json.dumps(dict(repeats=repeats,seed_start=202600,cases=[asdict(c) for c in chosen],python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),indent=2)+'\n',encoding='utf-8')
    return summary


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',default='outputs/validation')
    p.add_argument('--repeats',type=int,default=30)
    p.add_argument('--case',action='append',choices=[c.name for c in cases()])
    a=p.parse_args(); run(a.output,a.repeats,a.case)


if __name__=='__main__': main()
