"""Independent confirmation of adaptive fitting and finite-delay diagnostics."""
import argparse
import json
import platform
from dataclasses import replace, asdict
from pathlib import Path
import numpy as np
import scipy
from dshi_lab.validation import Case, waveform
from dshi_lab.spectral import estimate_spectrum, resolution_flags
from dshi_lab.robustness import (adaptive_fit, shape_score, independent_mean_interval,
    success_lower_bound, delayed_beat)


def run_case(case, seeds, delay_ratio=None):
    rows=[]
    for seed in seeds:
        row={'seed':seed,'fit_hz':None,'resolved':False,'shape_score':None,'coherent_power':None,'error':None}
        if delay_ratio is None:
            t,v=waveform(case,seed)
        else:
            t,v,z,tau=delayed_beat(fs=case.fs,duration_s=case.duration,center_hz=case.center,
                optical_fwhm_hz=case.width/2,delay_s=delay_ratio/(np.pi*case.width/2),seed=seed,snr_db=case.snr_db)
            row.update(coherent_power=float(abs(z.mean())**2),realized_delay_s=tau)
        f,p,d=estimate_spectrum(t,v,segment_samples=round(case.fs*case.segment_duration),window=case.window)
        try:
            fit,info=adaptive_fit(f,p,expected_center_hz=case.center,search_half_span_hz=2e6)
            row.update(fit_hz=fit.beat_fwhm_hz,fit_half_span_hz=info['fit_half_span_hz'],
                resolved='linewidth_near_spectral_resolution' not in resolution_flags(d,beat_fwhm_hz=fit.beat_fwhm_hz),
                shape_score=shape_score(f,p,fit))
        except (ValueError,RuntimeError) as exc:
            row['error']=str(exc)
        rows.append(row)
    return rows


def summarize(case,rows,threshold,truth=True):
    good=[r for r in rows if r['resolved']]
    v=np.array([r['fit_hz'] for r in good]); scores=[r['shape_score'] for r in good if r['shape_score'] is not None]
    n=len(rows); covered=0; complete=0; groups=n//5
    if truth:
        for i in range(groups):
            group=rows[5*i:5*i+5]
            if all(r['resolved'] for r in group):
                ci=independent_mean_interval([r['fit_hz'] for r in group]); complete+=1
                covered+=ci['lower']<=case.width<=ci['upper']
    return dict(n=n,fit_success=sum(r['fit_hz'] is not None for r in rows),resolved=len(good),
        lower_success_bound=success_lower_bound(len(good),n),
        bias=float(v.mean()/case.width-1) if truth and len(v) else None,
        scatter=float(v.std(ddof=1)/case.width) if truth and len(v)>1 else None,
        nrmse=float(np.sqrt(np.mean((v/case.width-1)**2))) if truth and len(v) else None,
        median_fit_hz=float(np.median(v)) if len(v) else None,
        shape_evaluable=len(scores),shape_flagged=sum(s>threshold for s in scores),
        shape_median=float(np.median(scores)) if scores else None,
        groups=groups if truth else None,complete_groups=complete if truth else None,
        covered_groups=covered if truth else None)


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--output',default='outputs/confirmation'); a=p.parse_args()
    out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
    b=Case(); training=run_case(b,range(303000,303080))
    threshold=float(np.quantile([r['shape_score'] for r in training if r['resolved'] and r['shape_score'] is not None],.95))
    narrow=replace(b,name='narrow_resolved',width=10e3,duration=.02,segment_duration=.002)
    narrow_training=run_case(narrow,range(303100,303180))
    narrow_threshold=float(np.quantile([r['shape_score'] for r in narrow_training if r['resolved'] and r['shape_score'] is not None],.95))
    results={'shape_threshold':threshold,'narrow_shape_threshold':narrow_threshold,'training':training,'narrow_training':narrow_training,'software':dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),'cases':{}}
    for c,n in [(b,320),(narrow,120),
                (replace(b,name='drift',drift_hz=176e3),60),(replace(b,name='doublet',doublet_hz=352e3),60)]:
        rows=run_case(c,range(304000,304000+n)); s=summarize(c,rows,threshold,c.has_truth)
        if c.name=='narrow_resolved':
            s['shape_flagged_narrow_threshold']=sum(r['shape_score'] is not None and r['resolved'] and r['shape_score']>narrow_threshold for r in rows)
        results['cases'][c.name]=dict(config=asdict(c),summary=s,rows=rows); print(c.name,s,flush=True)
        (out/'confirmation.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    for ratio in (.1,1.,3.,6.):
        rows=run_case(b,range(305000,305030),ratio); s=summarize(b,rows,threshold,False)
        s.update(coherent_fraction_theory=float(np.exp(-2*np.pi*b.width/2*rows[0]['realized_delay_s'])),
                 mean_sample_coherent_fraction=float(np.mean([r['coherent_power'] for r in rows])))
        results['cases'][f'delay_{ratio}']=dict(config=asdict(b),delay_ratio=ratio,summary=s,rows=rows); print(ratio,s,flush=True)
        (out/'confirmation.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')


if __name__=='__main__': main()
