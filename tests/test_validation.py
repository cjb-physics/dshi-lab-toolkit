import json
import numpy as np
from dshi_lab.validation import Case, cases, waveform, trial, summarize, run


def test_cases_and_seed():
    names=[c.name for c in cases()]
    assert len(names)==len(set(names))
    c=Case(duration=.001)
    t,v=waveform(c,42); t2,v2=waveform(c,42)
    np.testing.assert_array_equal(v,v2)
    assert len(t)==round(c.fs*c.duration)


def test_stress_truth():
    c=Case(name='stress',drift_hz=176e3)
    assert not c.has_truth
    rows=trial(c,42)
    assert len(rows)==2 and all(r['truth_hz'] is None and r['relative_error'] is None for r in rows)


def test_summary_and_output(tmp_path):
    s=run(tmp_path,repeats=2,selected=['baseline'])
    assert len(s)==2 and all(x['n']==2 for x in s)
    assert all(x['success']==2 and x['max_parseval']<1e-8 for x in s)
    assert all(abs(x['bias'])<.2 for x in s)
    assert json.loads((tmp_path/'summary.json').read_text())==s
    assert (tmp_path/'trials.csv').exists()


def test_failure_accounting():
    r=trial(Case(),42)[0]; fail=dict(r,fit_hz=None,relative_error=None,center_error_hz=None,error='test',flags='')
    a=summarize([r,fail])[0]
    assert a['n']==2 and a['success']==1 and a['scatter'] is None
