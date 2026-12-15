# DSHI-Lab

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25224363.svg)](https://doi.org/10.5281/zenodo.25224363) [![Offline tests and package build](https://github.com/cjb-physics/dshi-lab-toolkit/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/cjb-physics/dshi-lab-toolkit/actions/workflows/ci.yml)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) [![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](pyproject.toml)

**Version 1.0.0 | Author: Cody Brannan**

Research software for delayed self-heterodyne (DSHI) laser linewidth characterization. Offline analysis is synthetically validated; live LeCroy acquisition is experimental and has not been hardware-certified.

DSHI-Lab processes uniformly sampled RF beat voltage records, produces normalized voltage power spectral densities, and fits Lorentzian beat profiles. The software was developed independently of a specific optical setup, motivated by narrow-linewidth laser characterization for sodium laser guide star applications. No oscilloscope is needed for offline analysis or synthetic demonstrations.

![Synthetic beat spectrum](figures/02_beat_spectrum.png)

*Bundled illustrative spectrum: synthetic 80 MHz beat, 176 kHz nominal RF FWHM. The original example figures use the least-squares estimator; the acquisition/analysis CLI defaults to the Gamma-type estimator. No measured lab data are represented by these figures.*

## Quick start

Install Python 3.10 or later. From the repository directory on Windows (PowerShell):

~~~powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e ".[test,notebook]"
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe examples/run_synthetic.py
~~~

On macOS/Linux use python3 -m venv .venv and .venv/bin/python instead of the Windows executable. Reuse an existing environment if available. The example generates three figures and a metrics JSON in outputs/synthetic/.

For the current end-to-end workflow and full diagnostics, open examples/acquisition_demo.ipynb in JupyterLab; it starts in synthetic mode. See the [user guide](docs/user_guide.md) for launch instructions, offline CSV input, optional acquisition and reading results. Keep personal notebook copies and measurement files in ignored local directories.

## Features and scientific scope

- Real, uniformly sampled voltage records; calibrated CSV or experimental LeCroy WAVEDESC replay/acquisition.
- One-sided voltage PSD (V²/Hz); Welch or full-record periodogram, five windows, ENBW, native resolution and Parseval checks.
- Lorentzian fitting using Gamma/Whittle-type quasi-likelihood or least squares; adaptive fit span optional.
- Direct half-power, residual, fit-span, shape and block-repeatability diagnostics.
- Independent-acquisition mean intervals and an opt-in, model-conditional single-trace bootstrap API.
- Synthetic phase-diffusion and finite-delay models; reproducible Monte Carlo and instrument stress studies.

The primary result is the **RF beat FWHM**, not automatically the optical linewidth. Optical FWHM = RF FWHM/2 only for the independently justified, sufficiently long-delay Lorentzian regime. The CLI requires explicit opt-in; supplied delay qualification can suppress the conversion. A shape score or successful optimization does not establish model validity. No calibrated hardware uncertainty, general non-Lorentzian retrieval, or short-delay linewidth estimator is provided.

## Example figures

| Raw waveform excerpt | Relative PSD | Linear PSD fit and residual |
|---|---|---|
| ![Synthetic waveform](figures/01_time_trace.png) | ![Synthetic PSD](figures/02_beat_spectrum.png) | ![Synthetic fit](figures/03_lorentzian_fit.png) |

These are preserved synthetic examples, not experimental results.

## Documentation

- [User guide and worked examples](docs/user_guide.md)
- [API and output reference](docs/api_reference.md)
- [Spectral analysis](docs/spectral_analysis.md) and [linewidth characterization](docs/linewidth_analysis.md)
- [Pilot validation](docs/validation.md), [independent confirmation](docs/validation_confirmation.md), [stress and uncertainty study](docs/validation_stress.md)
- [Hardware adapter](docs/hardware.md) and [pending physical acceptance protocol](docs/hardware_acceptance.md)
- [Scientific references](docs/references.md)

## Reproduce a small validation run

~~~powershell
.\.venv\Scripts\python.exe -m dshi_lab.validation --repeats 3 --case baseline --output outputs/validation_smoke
~~~

The validation documentation records larger runs, seeds, settings, statistics and limitations. Full Monte Carlo sweeps are optional and considerably more expensive than automated tests. The benchmark figures and summaries are synthetic. See the documentation for the precise tested regimes; neither fit success nor accuracy in one configuration is a field-performance guarantee.

## Citation, license and contributions

**Author and copyright holder:** Cody Brannan. Released under the [MIT License](LICENSE).

If you use DSHI-Lab in research, cite the exact software version using [CITATION.cff](CITATION.cff). The initial citation is:

> Brannan, C. (2026). *DSHI-Lab: A Python Toolkit for Delayed Self-Heterodyne Laser Linewidth Characterization* (Version v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25224363

- [Archived v1.0.0 source and version DOI](https://doi.org/10.5281/zenodo.25224363) — published December 15, 2026 (Zenodo record date).
- [Concept DOI (all versions)](https://doi.org/10.5281/zenodo.25224362) — resolves to the latest archived version.
- [GitHub release v1.0.0](https://github.com/cjb-physics/dshi-lab-toolkit/releases/tag/v1.0.0).

For reproducibility, cite the version-specific DOI of the software used. The Zenodo archive is a citable software record, not a peer-reviewed article or certification.

AI tools assisted software development, testing, analysis and documentation. The author has continuously reviewed the work and takes responsibility for the released software.

Report problems with a minimal synthetic reproducer; do not share private lab traces, instrument identifiers or confidential data.

See [contribution and review guidance](CONTRIBUTING.md).
