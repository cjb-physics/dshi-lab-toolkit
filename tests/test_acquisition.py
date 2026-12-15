import struct
import numpy as np
import pytest
from dshi_lab.acquisition import decode_wavedesc, capture_existing, save_capture
from dshi_lab.waveform import load_csv
from dshi_lab.cli import analyze


def fixture(order='>',word=False,first=0,last=15,user=b''):
    d=bytearray(346); d[:8]=b'WAVEDESC'; d[16:26]=b'LECROY_2_3'
    def put(fmt,i,v): struct.pack_into(order+fmt,d,i,v)
    for i,v in {32:int(word),34:int(order=='<'),172:8,174:1}.items(): put('h',i,v)
    for i,v in {36:346,40:len(user),60:16*(1+word),116:16,124:first,128:last,136:1,144:1,148:1}.items(): put('i',i,v)
    put('f',156,.125);put('f',160,-.25);put('f',176,2e-9);put('d',180,-1e-8)
    d[196:197]=b'V';d[244:245]=b'S'
    adc=np.arange(-8,8,dtype=np.dtype(order+'i2' if word else 'i1'))
    payload=bytes(d)+user+adc.tobytes(); return b'WF? #9'+f'{len(payload):09d}'.encode()+payload+b'\n'

@pytest.mark.parametrize('order,word',[('>',False),('<',False),('>',True),('<',True)])
def test_decode(order,word):
    w=decode_wavedesc(fixture(order,word,first=2,last=14,user=b'hello'))
    assert np.array_equal(w.raw_adc,np.arange(-6,7))
    assert np.allclose(w.voltage_v,w.raw_adc*.125+.25)
    assert w.sample_rate_hz==pytest.approx(500e6)
    assert w.time_s[0]==pytest.approx(-6e-9,abs=1e-15)

@pytest.mark.parametrize('offset,fmt,val',[(36,'i',345),(60,'i',17),(144,'i',2),(136,'i',2),(316,'h',1),(318,'h',1),(128,'i',99),(176,'f',0)])
def test_bad_descriptor(offset,fmt,val):
    raw=bytearray(fixture()); start=raw.index(b'WAVEDESC'); struct.pack_into('>'+fmt,raw,start+offset,val)
    with pytest.raises(ValueError): decode_wavedesc(bytes(raw))

def test_truncated_and_trailing():
    raw=fixture()
    for bad in [raw[:-3],raw+b'junk',b'no waveform']:
        with pytest.raises(ValueError): decode_wavedesc(bad)

class FakeScope:
    def __init__(self): self.commands=[]; self.closed=False
    def query(self,s): self.commands.append(s); return 'LECROY,LC534AL,TEST,08.1.0'
    def write(self,s): self.commands.append(s)
    def read_raw(self): return fixture()
    def close(self): self.closed=True
class FakeRM:
    def __init__(self): self.scope=FakeScope()
    def open_resource(self,s): return self.scope

def test_mock_transfer(tmp_path):
    rm=FakeRM(); w,raw=capture_existing('GPIB0::5::INSTR',resource_manager=rm)
    assert rm.scope.closed and rm.scope.commands[-1]=='C1:WF?'
    assert 'COMM_FORMAT DEF9,BYTE,BIN' in rm.scope.commands
    path=save_capture(w,raw,tmp_path)
    assert (tmp_path/'response.bin').read_bytes()==raw
    other=load_csv(path); np.testing.assert_array_equal(other.voltage_v,w.voltage_v)
    np.testing.assert_array_equal(other.raw_adc,w.raw_adc)
    with pytest.raises(FileExistsError): save_capture(w,raw,tmp_path)

def test_legacy_csv(tmp_path):
    p=tmp_path/'test.csv'; np.savetxt(p,np.column_stack((np.arange(16)*2e-9,np.arange(16)*.1,np.arange(16))),delimiter=',',header='Time(s),Voltage(V),Raw_ADC',comments='')
    w=load_csv(p); assert w.sample_rate_hz==pytest.approx(500e6)
    with pytest.raises(ValueError,match='Nyquist'): analyze(w,tmp_path/'bad',center_hz=300e6,half_span_hz=1e6,segment_samples=16)
