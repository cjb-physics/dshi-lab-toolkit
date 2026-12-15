import numpy as np
import pytest
from dshi_lab.analysis import lorentzian
from dshi_lab.characterization import fit_power, direct_fwhm, characterize, block_repeatability
from dshi_lab.spectral import estimate_spectrum
from dshi_lab.synthetic import simulate_beat

@pytest.mark.parametrize('estimator',['gamma','least_squares'])
def test_exact_fit(estimator):
    f=np.linspace(79e6,81e6,1001); p=lorentzian(f,80.03e6,176e3,2e-8,1e-10)
    fit=fit_power(f,p,expected_center_hz=80e6,half_span_hz=1e6,estimator=estimator,assume_long_delay_lorentzian=True)
    assert fit.center_hz==pytest.approx(80.03e6,abs=1)
    assert fit.beat_fwhm_hz==pytest.approx(176e3,rel=1e-5)
    assert fit.long_delay_laser_fwhm_hz==pytest.approx(88e3,rel=1e-5)

def test_direct_crossings():
    f=np.arange(-1000.,1001.); p=lorentzian(f,0,50,2,0.01)
    d=direct_fwhm(f,p,center_hz=0,half_span_hz=1000)
    assert d['fwhm_hz']==pytest.approx(50,rel=.002)
    assert d['left_hz']==pytest.approx(-d['right_hz'])
    assert direct_fwhm(f,np.ones_like(f),center_hz=0,half_span_hz=1000)['fwhm_hz'] is None

def test_direct_invalid():
    with pytest.raises(ValueError): direct_fwhm(np.arange(20),np.ones(20),center_hz=10,half_span_hz=10,smoothing_hz=-1)

def test_synthetic_characterization():
    t,v=simulate_beat(sample_rate_hz=10e6,center_hz=2e6,beat_fwhm_hz=80e3,duration_s=.08)
    f,p,d=estimate_spectrum(t,v,segment_samples=20000)
    fit=fit_power(f,p,expected_center_hz=2e6,half_span_hz=500e3)
    assert fit.beat_fwhm_hz==pytest.approx(80e3,rel=.12)
    assert fit.long_delay_laser_fwhm_hz is None
    a=characterize(f,p,d,fit,center_hz=2e6,half_span_hz=500e3)
    assert len(a['fit_span_results'])==3
    assert a['max_fit_span_fractional_change']<.15
    assert a['fit_lorentzian_area_v2']>0
    b=block_repeatability(t,v,d,center_hz=2e6,half_span_hz=500e3,long_delay=True)
    assert b['status']=='ok' and b['successful_blocks']==4
    assert b['beat_fwhm_sd_hz']>0
    assert b['laser_fwhm_sd_hz']==b['beat_fwhm_sd_hz']/2

def test_insufficient_block_data():
    t=np.arange(1000)/10000; v=np.sin(t*1000)
    _,_,d=estimate_spectrum(t,v,segment_samples=500)
    b=block_repeatability(t,v,d,center_hz=1000,half_span_hz=500)
    assert b['status']=='insufficient_samples' and b['beat_fwhm_sd_hz'] is None
