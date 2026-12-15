"""Synthetic long-delay-equivalent beat: Wiener phase diffusion, no lab data."""
import numpy as np

def simulate_beat(*, sample_rate_hz=250e6, duration_s=0.01, center_hz=80e6,
                  beat_fwhm_hz=176e3, amplitude_v=0.1, noise_std_v=0.015, seed=2026):
    if not (0 < center_hz < sample_rate_hz/2 and beat_fwhm_hz > 0 and duration_s > 0):
        raise ValueError('Invalid synthetic waveform parameters.')
    rng=np.random.default_rng(seed)
    n=int(round(sample_rate_hz*duration_s)); t=np.arange(n)/sample_rate_hz
    # Var[phase(t+dt)-phase(t)] = 2*pi*Gamma*dt produces a Lorentzian of FWHM Gamma.
    phase=np.cumsum(rng.normal(0,np.sqrt(2*np.pi*beat_fwhm_hz/sample_rate_hz),n))
    v=amplitude_v*np.cos(2*np.pi*center_hz*t+phase)+rng.normal(0,noise_std_v,n)
    return t,v
