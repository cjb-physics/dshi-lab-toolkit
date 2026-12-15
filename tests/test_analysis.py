import numpy as np
import pytest
from dshi_lab.analysis import fit_beat, lorentzian, spectrum
from dshi_lab.synthetic import simulate_beat

def test_exact_model():
    f=np.arange(79e6,81e6+1,2000)
    p=lorentzian(f,80.03e6,176e3,2e-8,1e-10)
    result=fit_beat(f,p,expected_center_hz=80e6,half_span_hz=1e6,assume_long_delay_lorentzian=True)
    assert result.center_hz==pytest.approx(80.03e6,abs=1)
    assert result.beat_fwhm_hz==pytest.approx(176e3,rel=1e-5)
    assert result.long_delay_laser_fwhm_hz==pytest.approx(88e3,rel=1e-5)
    assert fit_beat(f,p,expected_center_hz=80e6,half_span_hz=1e6).long_delay_laser_fwhm_hz is None

def test_psd_power():
    fs=100000; t=np.arange(100000)/fs; v=0.2*np.cos(2*np.pi*10000*t)
    f,p=spectrum(t,v,segment_samples=10000)
    assert np.sum(p)*(f[1]-f[0])==pytest.approx(.2**2/2,rel=1e-5)
    assert f[np.argmax(p)]==pytest.approx(10000,abs=1)

def test_invalid_times():
    with pytest.raises(ValueError): spectrum([0,1,2,3,4,5,6,8],[0]*8,segment_samples=8)

def test_synthetic_waveform():
    t,v=simulate_beat()
    f,p=spectrum(t,v,segment_samples=125000)
    result=fit_beat(f,p,expected_center_hz=80e6,half_span_hz=1e6,assume_long_delay_lorentzian=True)
    assert result.beat_fwhm_hz==pytest.approx(176e3,rel=.15)
    assert result.center_hz==pytest.approx(80e6,abs=20000)
