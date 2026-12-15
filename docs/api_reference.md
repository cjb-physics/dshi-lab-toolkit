# API and output reference

Arguments are in SI units unless a name explicitly indicates dB, ADC counts or another unit. Use the version-specific documentation when reproducing an analysis; interfaces may evolve in later releases.

| Module | Function / class | Purpose |
|---|---|---|
| waveform | Waveform, load_csv, save_waveform | Validated time/voltage arrays and CSV I/O |
| acquisition | capture_existing, decode_wavedesc, save_capture | Experimental instrument transfer, binary decoding and preservation |
| spectral | estimate_spectrum, resolution_flags | PSD and sampling/window diagnostics |
| analysis | spectrum, fit_beat, lorentzian | Compatibility Welch/least-squares API and model |
| characterization | fit_power, direct_fwhm, characterize, block_repeatability | Current fit estimators and diagnostics |
| robustness | adaptive_fit, shape_score, delay_diagnostics, delayed_beat | Data-driven span, shape and finite-delay checks |
| robustness | independent_mean_interval, success_lower_bound | Independent-acquisition statistics |
| stress | bootstrap_interval, simulate, digitize, voigt_cases | Conditional uncertainty and synthetic stress |
| cli | analyze | Pipeline with JSON, CSV and figures |
| synthetic | simulate_beat | Seeded equivalent RF beat |

### Minimal Python workflow

~~~python
from dshi_lab.synthetic import simulate_beat
from dshi_lab.waveform import Waveform
from dshi_lab.cli import analyze

t, v = simulate_beat()
metrics = analyze(
    Waveform(t, v), "outputs/api_demo",
    center_hz=80e6, half_span_hz=1e6,
    segment_samples=125000, long_delay=False,
)
print(metrics["beat_fwhm_hz"])
~~~

This synthetic RF measurement deliberately does not infer optical linewidth.

### Output fields

| Key | Interpretation |
|---|---|
| waveform | Timebase, sample count and voltage summaries |
| center_hz / beat_fwhm_hz | Fitted RF center and full width |
| peak_above_floor_v2_per_hz / floor_v2_per_hz | Linear PSD parameters |
| peak_to_floor_db | Excess peak/background ratio, not calibrated SNR |
| long_delay_laser_fwhm_hz | Conditional optical width; null when not requested or disqualified |
| spectral_diagnostics | Native and grid spacing, ENBW, segments, Parseval and settings |
| quality_flags | Heuristic alerts, not exhaustive model-validity tests |
| linewidth_diagnostics | Direct width, residuals, fitted area, span sensitivity |
| block_repeatability | Disjoint-block scatter and status, not full-fit uncertainty |
| adaptive_selection | Selected band or null |
| shape_score | Descriptive residual, no universal rejection threshold |
| delay_diagnostics | Supplied independent delay check or null |

See methodology pages for each quantity. Acquisition additionally preserves raw transfer bytes, calibrated waveform and metadata before a fit. Store these privately.
