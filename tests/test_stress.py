import numpy as np
import pytest
from dataclasses import replace
from dshi_lab.stress import StressCase,cases,digitize,simulate,measure,bootstrap_interval,lower_bound,voigt_cases


def test_adc():
    v,d=digitize([-2.,-1.,0.,1.,2.],3,1.)
    assert d['clipped_fraction']==.4 and d['endpoint_fraction']==.8
    assert d['adc_step_v']==pytest.approx(2/7)
    assert np.all(abs(v)<=1)
    with pytest.raises(ValueError): digitize([0],1,1)


def test_stress_generation():
    assert len({c.name for c in cases()})==len(cases())==12
    c=replace(StressCase(),duration=.001,colored_rms_hz=100e3,bits=4,cutoff_hz=4e6)
    t,v,d=simulate(c,42); _,v2,d2=simulate(c,42)
    np.testing.assert_array_equal(v,v2)
    assert len(t)==20000 and d==d2 and np.unique(v).size<=16


def test_measure_and_bounds():
    c=StressCase(); t,v,_=simulate(c,42)
    f=measure(t,v,center_hz=c.center,search_half_span_hz=1e6,segment_samples=10000)
    assert f.beat_fwhm_hz==pytest.approx(c.width,rel=.15)
    assert lower_bound(320,320)==pytest.approx(.05**(1/320))


def test_conditional_bootstrap():
    c=StressCase(); t,v,_=simulate(c,42)
    r=bootstrap_interval(t,v,center_hz=c.center,search_half_span_hz=1e6,segment_samples=10000,repeats=39,seed=7)
    assert r['status']=='model_conditional' and r['successful']>=38
    assert 0<r['lower_hz']<r['upper_hz'] and r['attempts']==39
    assert 'white_phase_diffusion' in r['model']


def test_voigt():
    rows=voigt_cases()
    assert len(rows)==10
    assert rows[0]['true_voigt_fwhm_hz']==pytest.approx(176e3)
    assert rows[0]['fit_hz']==pytest.approx(176e3,rel=1e-5)
    assert rows[-1]['true_voigt_fwhm_hz']>rows[0]['true_voigt_fwhm_hz']
