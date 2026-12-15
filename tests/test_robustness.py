import numpy as np
import pytest
from dshi_lab.analysis import lorentzian
from dshi_lab.robustness import (adaptive_fit, shape_score, independent_mean_interval,
    success_lower_bound, delay_diagnostics, delayed_beat)


def test_adaptive_exact():
    f=np.arange(0,12e6+1,2000); p=lorentzian(f,6.02e6,176e3,1.,.01)
    fit,d=adaptive_fit(f,p,expected_center_hz=6e6,search_half_span_hz=2e6)
    assert fit.beat_fwhm_hz==pytest.approx(176e3,rel=1e-5)
    assert d['fit_half_span_hz']==pytest.approx(6*176e3,rel=1e-5)
    assert shape_score(f,p,fit)<1e-5


def test_intervals():
    d=independent_mean_interval([1,2,3,4,5])
    assert d['mean']==3 and d['lower']==pytest.approx(1.0367568)
    assert success_lower_bound(300,300)==pytest.approx(.05**(1/300))
    assert success_lower_bound(0,10)==0


def test_delay_physics():
    d=delay_diagnostics(6/(np.pi*88000),88000)
    assert d['maximum_coherent_fraction']==pytest.approx(np.exp(-12))
    assert delay_diagnostics(.1/(np.pi*88000),88000)['passes_delay_heuristic'] is False
    _,_,z,tau=delayed_beat(fs=20e6,duration_s=.04,center_hz=6e6,optical_fwhm_hz=88000,delay_s=.2/(np.pi*88000),seed=7)
    assert np.abs(z.mean())**2==pytest.approx(np.exp(-2*np.pi*88000*tau),abs=.025)
    lag=10
    assert np.mean(z[lag:]*z[:-lag].conj()).real==pytest.approx(np.exp(-2*np.pi*88000*min(lag/20e6,tau)),abs=.025)


def test_cli_delay_guard(tmp_path):
    from dshi_lab.cli import analyze
    from dshi_lab.waveform import Waveform
    from dshi_lab.validation import Case, waveform
    t,v=waveform(Case(),42)
    r=analyze(Waveform(t,v),tmp_path,center_hz=6e6,half_span_hz=2e6,segment_samples=10000,
        adaptive_span=True,long_delay=True,delay_s=1e-7,minimum_optical_fwhm_hz=88000,repeatability_blocks=0)
    assert r['adaptive_selection'] is not None
    assert r['long_delay_laser_fwhm_hz'] is None and not r['assume_long_delay_lorentzian']
    assert 'delay_heuristic_not_met' in r['quality_flags']
