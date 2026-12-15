"""Linewidth diagnostics on linear PSD; uncertainty is descriptive, not calibrated."""
import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.optimize import minimize
from .analysis import BeatFit, fit_beat, lorentzian
from .spectral import estimate_spectrum, resolution_flags


def fit_power(f, p, *, expected_center_hz, half_span_hz,
              assume_long_delay_lorentzian=False, estimator='gamma'):
    """Gamma/Whittle-type quasi-likelihood or legacy linear least squares.

    Correlated or windowed bins are not independent; no likelihood-based CI
    is claimed. The mean PSD model is Lorentzian plus constant background.
    """
    if estimator not in ('gamma', 'least_squares'):
        raise ValueError('Unknown fit estimator.')
    initial = fit_beat(f, p, expected_center_hz=expected_center_hz,
                       half_span_hz=half_span_hz,
                       assume_long_delay_lorentzian=assume_long_delay_lorentzian)
    if estimator == 'least_squares':
        return initial
    f, p = np.asarray(f, float), np.asarray(p, float)
    mask = abs(f-expected_center_hz) <= half_span_hz
    x = (f[mask]-expected_center_hz)/half_span_hz
    scale = float(p[mask].max()); y = p[mask]/scale
    df = initial.bin_spacing_hz/half_span_hz
    # Rescale frequency and power to keep optimization numerically stable.
    q0 = [(initial.center_hz-expected_center_hz)/half_span_hz,
          initial.beat_fwhm_hz/half_span_hz,
          initial.peak_above_floor_v2_per_hz/scale,
          max(initial.floor_v2_per_hz/scale, 1e-9)]
    def objective(q):
        c, g, a, b = q
        z = (x-c)/g
        h = 1/(1+4*z*z)
        mu = b+a*h
        loss = np.mean(np.log(mu)+y/mu)
        d = (1-y/mu)/mu
        jac = np.array([8*a*z*h*h/g, 8*a*z*z*h*h/g, h, np.ones_like(h)])
        return loss, jac @ d / len(x)
    opt = minimize(objective, q0, jac=True, method='L-BFGS-B',
                   bounds=[(-1,1),(df,2),(1e-12,None),(1e-12,None)],
                   options={'maxiter':2000,'ftol':1e-13,'gtol':1e-8})
    if not opt.success or not np.isfinite(opt.x).all():
        raise ValueError('Gamma quasi-likelihood fit did not converge.')
    c,g,a,b = opt.x
    if g < 5*df or abs(c)+g/2 >= 1:
        raise ValueError('Fit unresolved or half-maximum outside fit window.')
    width = float(g*half_span_hz)
    return BeatFit(float(expected_center_hz+c*half_span_hz),width,
                   float(a*scale),float(b*scale),initial.bin_spacing_hz,
                   float(10*np.log10(a/b)) if b>1e-6*a else None,
                   width/2 if assume_long_delay_lorentzian else None)


def direct_fwhm(f, p, *, center_hz, half_span_hz, smoothing_hz=0):
    """Model-independent nearest half-power crossings of optionally smoothed PSD.

    Baseline = mean of outer 10% of bins at each edge. This may include wings;
    smoothing and noise affect the result. None means a crossing is unavailable.
    """
    f,p = np.asarray(f,float),np.asarray(p,float)
    if f.ndim != 1 or f.shape != p.shape or f.size < 12 or not np.isfinite(f).all() or not np.isfinite(p).all() or np.any(p<0):
        raise ValueError('Invalid frequency or PSD arrays.')
    df = float(np.median(np.diff(f)))
    if df<=0 or not np.allclose(np.diff(f),df,rtol=1e-5,atol=0):
        raise ValueError('Frequency grid must be increasing and uniform.')
    if not np.isfinite([center_hz,half_span_hz,smoothing_hz]).all() or half_span_hz<=0 or smoothing_hz<0:
        raise ValueError('Invalid direct-width settings.')
    mask = abs(f-center_hz)<=half_span_hz
    x,y = f[mask],p[mask]
    if x.size < 12:
        raise ValueError('Insufficient bins in direct-width band.')
    k = max(1, 2*int(smoothing_hz/(2*df))+1)
    if k >= len(y)//5:
        raise ValueError('Smoothing span too wide for direct-width band.')
    s = uniform_filter1d(y,size=k,mode='nearest') if k>1 else y
    edge=max(2,len(y)//10)
    base=float(np.mean(np.r_[s[:edge],s[-edge:]])); i=int(np.argmax(s))
    peak=float(s[i]); half=base+(peak-base)/2
    out={'fwhm_hz':None,'left_hz':None,'right_hz':None,'peak_hz':float(x[i]),
         'baseline_v2_per_hz':base,'half_power_v2_per_hz':half,
         'smoothing_bins':k,'smoothing_hz':float(k*df)}
    if peak<=base or i<edge or i>=len(y)-edge:
        return out
    left=np.flatnonzero(s[:i]<=half); right=np.flatnonzero(s[i+1:]<=half)
    if not left.size or not right.size:
        return out
    l=int(left[-1]); r=int(right[0]+i+1)
    a=float(x[l]+(half-s[l])*(x[l+1]-x[l])/(s[l+1]-s[l]))
    b=float(x[r-1]+(half-s[r-1])*(x[r]-x[r-1])/(s[r]-s[r-1]))
    out.update(fwhm_hz=b-a,left_hz=a,right_hz=b)
    return out


def characterize(f,p,diag,fit,*,center_hz,half_span_hz,estimator='gamma',
                 smoothing_native_bins=5):
    """Independent width, residuals, noise-floor metric and fit-span sensitivity."""
    f,p=np.asarray(f,float),np.asarray(p,float)
    mask=abs(f-center_hz)<=half_span_hz
    model=lorentzian(f[mask],fit.center_hz,fit.beat_fwhm_hz,
                     fit.peak_above_floor_v2_per_hz,fit.floor_v2_per_hz)
    flags=[]
    try:
        if diag.method != 'welch' or diag.segment_count < 4:
            raise ValueError('Direct width requires an averaged spectrum.')
        direct=direct_fwhm(f,p,center_hz=center_hz,half_span_hz=half_span_hz,
                           smoothing_hz=smoothing_native_bins*diag.native_bin_spacing_hz)
    except ValueError:
        direct=None
    if not direct or direct['fwhm_hz'] is None:
        flags.append('direct_fwhm_unavailable')
    elif abs(direct['fwhm_hz']/fit.beat_fwhm_hz-1)>.2:
        flags.append('direct_width_disagrees')
    spans=[]
    for factor in (.75,1.,1.25):
        try:
            q=fit if factor==1 else fit_power(f,p,expected_center_hz=center_hz,
                    half_span_hz=half_span_hz*factor,estimator=estimator)
            spans.append({'half_span_hz':half_span_hz*factor,'beat_fwhm_hz':q.beat_fwhm_hz,
                          'center_hz':q.center_hz})
        except (ValueError,RuntimeError):
            spans.append({'half_span_hz':half_span_hz*factor,'beat_fwhm_hz':None,'center_hz':None})
    widths=[a['beat_fwhm_hz'] for a in spans if a['beat_fwhm_hz'] is not None]
    change=max(abs(w/fit.beat_fwhm_hz-1) for w in widths)
    if len(widths)!=len(spans): flags.append('fit_span_test_incomplete')
    if change>.1: flags.append('fit_span_sensitive')
    if fit.peak_to_floor_db is None: flags.append('floor_not_constrained')
    return {'direct_half_power':direct,'fit_span_results':spans,
            'max_fit_span_fractional_change':float(change),
            'residual_rms_over_fit_peak':float(np.sqrt(np.mean((p[mask]-model)**2))/fit.peak_above_floor_v2_per_hz),
            'fit_lorentzian_area_v2':float(np.pi*fit.peak_above_floor_v2_per_hz*fit.beat_fwhm_hz/2),
            'quality_flags':flags}


def block_repeatability(t,v,diag,*,center_hz,half_span_hz,estimator='gamma',
                        blocks=4,long_delay=False):
    """Fit disjoint time blocks; SD describes scatter, not full-fit confidence.

    No overlapping-block independence or calibrated CI is assumed. For full
    periodograms, block resolution differs; report it explicitly. Require all
    blocks to pass the native-resolution heuristic before reporting scatter.
    """
    if not isinstance(blocks,int) or blocks<4:
        raise ValueError('At least four blocks are required.')
    t,v=np.asarray(t),np.asarray(v)
    m=len(t)//blocks
    out={'requested_blocks':blocks,'successful_blocks':0,'block_samples':m,
         'unused_samples':len(t)-m*blocks,'block_results':[],
         'center_sd_hz':None,'beat_fwhm_sd_hz':None,'laser_fwhm_sd_hz':None}
    if m<8 or (diag.method=='welch' and m<diag.segment_samples):
        out['status']='insufficient_samples'; return out
    for i in range(blocks):
        sl=slice(i*m,(i+1)*m)
        try:
            f,p,d=estimate_spectrum(t[sl],v[sl],method=diag.method,window=diag.window,
                    segment_samples=diag.segment_samples if diag.method=='welch' else None,
                    overlap_samples=diag.overlap_samples if diag.method=='welch' else None)
            fit=fit_power(f,p,expected_center_hz=center_hz,half_span_hz=half_span_hz,estimator=estimator)
            if 'linewidth_near_spectral_resolution' in resolution_flags(d,beat_fwhm_hz=fit.beat_fwhm_hz):
                raise ValueError('Block linewidth unresolved.')
            out['block_results'].append({'block':i,'center_hz':fit.center_hz,
                       'beat_fwhm_hz':fit.beat_fwhm_hz,'enbw_hz':d.enbw_hz})
        except (ValueError,RuntimeError) as exc:
            out['block_results'].append({'block':i,'error':str(exc)})
    good=[r for r in out['block_results'] if 'beat_fwhm_hz' in r]
    out['successful_blocks']=len(good)
    if len(good)!=blocks:
        out['status']='incomplete'; return out
    out['status']='ok'
    out['center_sd_hz']=float(np.std([r['center_hz'] for r in good],ddof=1))
    out['beat_fwhm_sd_hz']=float(np.std([r['beat_fwhm_hz'] for r in good],ddof=1))
    if long_delay: out['laser_fwhm_sd_hz']=out['beat_fwhm_sd_hz']/2
    return out
