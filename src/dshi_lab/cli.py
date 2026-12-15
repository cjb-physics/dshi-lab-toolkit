"""Command line acquisition, binary replay and offline analysis."""
import argparse
import json
from pathlib import Path
import numpy as np
from .waveform import load_csv
from .acquisition import capture_existing, decode_wavedesc, save_capture
from .characterization import fit_power, characterize, block_repeatability
from .spectral import estimate_spectrum, resolution_flags
from .plotting import save_figures
from .robustness import adaptive_fit, shape_score, delay_diagnostics


def analyze(wave, output, *, center_hz, half_span_hz, segment_samples=None, long_delay=False, method='welch',
            window='hann', overlap_samples=None, nfft=None, estimator='gamma', repeatability_blocks=4,
            adaptive_span=False, delay_s=None, minimum_optical_fwhm_hz=None):
    if not (0 < center_hz-half_span_hz < center_hz+half_span_hz < wave.sample_rate_hz/2):
        raise ValueError('Requested beat band must be strictly inside (0, Nyquist).')
    f,p,diag=estimate_spectrum(wave.time_s,wave.voltage_v,method=method,
        segment_samples=segment_samples,window=window,overlap_samples=overlap_samples,nfft=nfft)
    if (delay_s is None) != (minimum_optical_fwhm_hz is None):
        raise ValueError('Supply both delay_s and an independent minimum optical FWHM, or neither.')
    delay = delay_diagnostics(delay_s,minimum_optical_fwhm_hz) if delay_s is not None else None
    requested_long_delay=long_delay
    long_delay=bool(long_delay and (delay is None or delay['passes_delay_heuristic']))
    extra_flags=[]
    if requested_long_delay and delay is None: extra_flags.append('delay_not_independently_verified')
    if delay is not None and not delay['passes_delay_heuristic']: extra_flags.append('delay_heuristic_not_met')
    requested_center,requested_span=center_hz,half_span_hz
    selection=None
    if adaptive_span:
        fit,selection=adaptive_fit(f,p,expected_center_hz=center_hz,search_half_span_hz=half_span_hz,
                    estimator=estimator,assume_long_delay_lorentzian=long_delay)
        center_hz,half_span_hz=selection['fit_center_hz'],selection['fit_half_span_hz']
        if selection['span_limited']: extra_flags.append('adaptive_span_limited_by_search_band')
    else:
        fit=fit_power(f,p,expected_center_hz=center_hz,half_span_hz=half_span_hz,
                      assume_long_delay_lorentzian=long_delay,estimator=estimator)
    metrics=characterize(f,p,diag,fit,center_hz=center_hz,half_span_hz=half_span_hz,estimator=estimator)
    repeat=block_repeatability(wave.time_s,wave.voltage_v,diag,center_hz=center_hz,half_span_hz=half_span_hz,
                  estimator=estimator,blocks=repeatability_blocks,long_delay=long_delay) if repeatability_blocks else None
    out=Path(output); out.mkdir(parents=True,exist_ok=True)
    result={'waveform':wave.summary(),'window':window,'segment_samples':diag.segment_samples,
            'overlap_samples':diag.overlap_samples,'spectral_diagnostics':diag.as_dict(),
            'quality_flags':resolution_flags(diag,beat_fwhm_hz=fit.beat_fwhm_hz)+metrics.pop('quality_flags')+extra_flags+
                (['block_repeatability_unavailable'] if repeat and repeat['status']!='ok' else []),
            'linewidth_diagnostics':metrics,'block_repeatability':repeat,
            'expected_center_hz':center_hz,'fit_half_span_hz':half_span_hz,
            'requested_center_hz':requested_center,'requested_half_span_hz':requested_span,
            'adaptive_selection':selection,'shape_score':shape_score(f,p,fit),
            'delay_diagnostics':delay,'requested_long_delay_lorentzian':requested_long_delay,

            'assume_long_delay_lorentzian':long_delay,'estimator':estimator,
            **fit.as_dict()}
    (out/'metrics.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    np.savetxt(out/'spectrum.csv',np.column_stack((f,p)),delimiter=',',header='frequency_hz,psd_v2_per_hz',comments='')
    save_figures(wave.time_s,wave.voltage_v,f,p,fit,out,half_span_hz=half_span_hz,expected_center_hz=center_hz,label='Waveform analysis', spectrum_label=f'{method.capitalize()} PSD')
    print(json.dumps(result,indent=2,allow_nan=False))
    return result


def _analysis_args(p):
    p.add_argument('--center-hz',type=float,required=True)
    p.add_argument('--half-span-hz',type=float,required=True)
    p.add_argument('--segment-samples',type=int)
    p.add_argument('--method',choices=['welch','periodogram'],default='welch')
    p.add_argument('--window',choices=['boxcar','hann','hamming','blackman','flattop'],default='hann')
    p.add_argument('--overlap-samples',type=int)
    p.add_argument('--nfft',type=int)
    p.add_argument('--long-delay-lorentzian',action='store_true')
    p.add_argument('--estimator',choices=['gamma','least_squares'],default='gamma')
    p.add_argument('--adaptive-span',action='store_true',help='Treat half-span as a broad RF search band')
    p.add_argument('--delay-s',type=float)
    p.add_argument('--minimum-optical-fwhm-hz',type=float,help='Independent conservative optical linewidth lower bound')
    p.add_argument('--repeatability-blocks',type=int,default=4,help='Disjoint blocks for scatter; 0 disables')


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('analyze',help='Analyze a calibrated CSV waveform')
    p.add_argument('csv',type=Path); p.add_argument('--output',type=Path,required=True); _analysis_args(p)
    p=sub.add_parser('decode',help='Replay a saved full WAVEDESC binary response')
    p.add_argument('binary',type=Path); p.add_argument('--output',type=Path,required=True)
    for cmd in ('capture','capture-analyze'):
        p=sub.add_parser(cmd,help='Read an existing manually stopped LeCroy trace')
        p.add_argument('--resource',required=True); p.add_argument('--channel',type=int,default=1)
        p.add_argument('--timeout-ms',type=int,default=120000); p.add_argument('--backend',default=None)
        p.add_argument('--transfer',choices=['BYTE','WORD'],default='BYTE'); p.add_argument('--output',type=Path,required=True)
        if cmd=='capture-analyze': _analysis_args(p)
    a=parser.parse_args(argv)
    if a.command=='analyze': wave=load_csv(a.csv)
    elif a.command=='decode':
        raw=a.binary.read_bytes(); wave=decode_wavedesc(raw); save_capture(wave,raw,a.output)
        print(json.dumps(wave.summary(),indent=2)); return
    else:
        # Raw capture is stored before any fit; keep it even if analysis fails.
        wave,raw=capture_existing(a.resource,channel=a.channel,timeout_ms=a.timeout_ms,backend=a.backend,transfer=a.transfer)
        save_capture(wave,raw,a.output)
        if a.command=='capture': print(json.dumps(wave.summary(),indent=2)); return
    analyze(wave,a.output/'analysis' if a.command=='capture-analyze' else a.output,center_hz=a.center_hz,
            half_span_hz=a.half_span_hz,segment_samples=a.segment_samples,long_delay=a.long_delay_lorentzian,
            method=a.method,window=a.window,overlap_samples=a.overlap_samples,nfft=a.nfft,estimator=a.estimator,repeatability_blocks=a.repeatability_blocks,
            adaptive_span=a.adaptive_span,delay_s=a.delay_s,minimum_optical_fwhm_hz=a.minimum_optical_fwhm_hz)

if __name__=='__main__': main()
