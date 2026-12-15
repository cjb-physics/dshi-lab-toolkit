import numpy as np
import pytest
from scipy.signal import periodogram
from dshi_lab.spectral import estimate_spectrum, resolution_flags


@pytest.mark.parametrize('window,enbw_bins', [('boxcar',1),('hann',1.5),('hamming',1.36282578875),('blackman',1.72675736961),('flattop',3.77024644744)])
def test_periodogram_windows(window,enbw_bins):
    fs=8192; t=np.arange(8192)/fs; v=.2*np.cos(2*np.pi*1024*t)+3
    f,p,d=estimate_spectrum(t,v,method='periodogram',window=window)
    assert f[np.argmax(p)]==pytest.approx(1024)
    assert d.enbw_hz/d.native_bin_spacing_hz==pytest.approx(enbw_bins,rel=1e-6)
    assert d.integrated_psd_v2==pytest.approx(.02,rel=1e-8)
    assert d.parseval_relative_error<1e-12
    assert d.segment_count==1


@pytest.mark.parametrize('nfft',[511,512,1023,1024])
def test_periodogram_matches_scipy(nfft):
    t=np.arange(511)/10000; v=np.random.default_rng(1).normal(size=t.size)
    f,p,d=estimate_spectrum(t,v,method='periodogram',window='blackman',nfft=nfft)
    f0,p0=periodogram(v,fs=d.sample_rate_hz,window='blackman',nfft=nfft)
    np.testing.assert_allclose(f,f0)
    np.testing.assert_allclose(p,p0,rtol=1e-12,atol=1e-15)
    assert d.parseval_relative_error<1e-12


def test_welch_overlap_and_padding():
    t=np.arange(1010)/10000; v=np.random.default_rng(2).normal(size=t.size)
    _,_,a=estimate_spectrum(t,v,segment_samples=200,overlap_samples=50)
    _,_,b=estimate_spectrum(t,v,segment_samples=200,overlap_samples=50,nfft=800)
    assert a.segment_count==6 and a.used_samples==950
    assert b.bin_spacing_hz==pytest.approx(a.bin_spacing_hz/4)
    assert b.enbw_hz==a.enbw_hz and b.native_bin_spacing_hz==a.native_bin_spacing_hz
    assert a.integrated_psd_v2==pytest.approx(b.integrated_psd_v2)
    assert b.parseval_relative_error<1e-12
    assert resolution_flags(b,beat_fwhm_hz=100)==['linewidth_near_spectral_resolution','unused_tail_samples']


def test_zero_signal():
    _,p,d=estimate_spectrum(np.arange(64),np.ones(64),method='periodogram')
    assert np.all(p==0) and d.parseval_relative_error==0


@pytest.mark.parametrize('kwargs',[{}, {'segment_samples':7}, {'segment_samples':8.5}, {'segment_samples':32,'overlap_samples':32}, {'segment_samples':32,'nfft':31}, {'method':'bad'}, {'method':'periodogram','segment_samples':32}, {'method':'periodogram','overlap_samples':1}, {'method':'periodogram','window':'bad'}])
def test_invalid_settings(kwargs):
    with pytest.raises(ValueError): estimate_spectrum(np.arange(64),np.ones(64),**kwargs)
