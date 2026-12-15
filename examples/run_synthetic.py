"""Run without an oscilloscope: python examples/run_synthetic.py"""
import json
from pathlib import Path
from dshi_lab.synthetic import simulate_beat
from dshi_lab.analysis import spectrum, fit_beat
from dshi_lab.plotting import save_figures

def main():
    t,v=simulate_beat()
    f,p=spectrum(t,v,segment_samples=125000)
    fit=fit_beat(f,p,expected_center_hz=80e6,half_span_hz=1e6,assume_long_delay_lorentzian=True)
    out=Path('outputs/synthetic'); out.mkdir(parents=True,exist_ok=True)
    result={'synthetic':True,'true_beat_fwhm_hz':176e3,'sample_rate_hz':250e6,'duration_s':.01,'segment_samples':125000,'window':'hann','overlap_samples':62500,'seed':2026,'fit_half_span_hz':1e6,**fit.as_dict()}
    (out/'metrics.json').write_text(json.dumps(result,indent=2)+'\n')
    save_figures(t,v,f,p,fit,out,half_span_hz=1e6,expected_center_hz=80e6)
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
