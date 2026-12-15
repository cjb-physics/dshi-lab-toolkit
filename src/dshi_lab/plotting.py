"""Three diagnostic figures, with linear-PSD fit and residuals."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from .analysis import lorentzian

def save_figures(t,v,f,p,fit,folder, *, half_span_hz, expected_center_hz=None, label='Synthetic example', spectrum_label='Welch PSD'):
    out=Path(folder); out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':130})
    fig,ax=plt.subplots(figsize=(8,3.4),layout='constrained')
    show=(t-t[0])<=250e-9
    ax.plot((t[show]-t[0])*1e9,v[show],lw=1.2)
    ax.set(xlabel='Time from first sample (ns)',ylabel='Voltage (V)',title=f'{label} — raw waveform excerpt'); ax.grid(alpha=.2)
    fig.savefig(out/'01_time_trace.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,3.6),layout='constrained')
    ref=max(p.max(),np.finfo(float).tiny)
    ax.plot(f/1e6,10*np.log10(np.maximum(p/ref,np.finfo(float).tiny)),lw=.8)
    ax.set(xlabel='RF frequency (MHz)',ylabel='Relative PSD (dB re peak)',title=f'{label} — beat spectrum',xlim=(max(0,(fit.center_hz-5*half_span_hz)/1e6),min(f[-1]/1e6,(fit.center_hz+5*half_span_hz)/1e6))); ax.grid(alpha=.2)
    fig.savefig(out/'02_beat_spectrum.png',dpi=180); plt.close(fig)
    mask=np.abs(f-(fit.center_hz if expected_center_hz is None else expected_center_hz))<=half_span_hz
    fx=f[mask]; y=p[mask]; model=lorentzian(fx,fit.center_hz,fit.beat_fwhm_hz,fit.peak_above_floor_v2_per_hz,fit.floor_v2_per_hz)
    x=(fx-fit.center_hz)/1e3; factor=1e12 # V²/Hz -> µV²/Hz
    fig,(ax,res)=plt.subplots(2,1,figsize=(8,5.2),sharex=True,gridspec_kw={'height_ratios':[3,1]},layout='constrained')
    ax.plot(x,y*factor,lw=.8,alpha=.75,label=spectrum_label); ax.plot(x,model*factor,lw=2,label='Lorentzian fit')
    hm=(fit.floor_v2_per_hz+fit.peak_above_floor_v2_per_hz/2)*factor
    ax.hlines(hm,-fit.beat_fwhm_hz/2e3,fit.beat_fwhm_hz/2e3,linestyles='--',label=f'FWHM = {fit.beat_fwhm_hz/1e3:.1f} kHz')
    ax.set(ylabel='PSD (µV²/Hz)',title=f'{label} — linear PSD fit'); ax.legend(); ax.grid(alpha=.2)
    res.plot(x,(y-model)*factor,lw=.8); res.axhline(0,lw=.8,color='gray'); res.set(xlabel='Frequency offset from fitted center (kHz)',ylabel='Residual'); res.grid(alpha=.2)
    fig.savefig(out/'03_lorentzian_fit.png',dpi=180); plt.close(fig)
