"""Experimental LeCroy single-sweep transfer adapter. No VISA import for offline use.

Descriptor reference: LeCroy LCXXX-RM-E Rev P, chapter 4 and Appendix B.
The 2_3 layout was observed in the original notebook, but real binary replay
and live instrument validation are outstanding. Only contiguous unprocessed
single sweeps in volts/seconds are supported.
"""
from datetime import datetime, timezone
from pathlib import Path
import re
import struct
import numpy as np
from .waveform import Waveform, save_waveform


def _payload(raw):
    if raw.startswith(b'WAVEDESC'):
        return raw
    # DEF9 (or another definite-length IEEE 488.2 block), optionally prefixed
    # with the scope's response mnemonic. Binary data is never stripped.
    m=re.match(rb'[^#\r\n]{0,64}#([1-9])',raw)
    if not m: raise ValueError('Missing definite-length waveform block.')
    n=int(m.group(1)); start=m.end()+n; size_text=raw[m.end():start]
    if len(size_text)!=n or not size_text.isdigit(): raise ValueError('Invalid block length header.')
    end=start+int(size_text)
    if end>len(raw) or raw[end:] not in (b'',b'\n',b'\r\n',b'\r'):
        raise ValueError('Truncated block or unexpected trailing bytes.')
    return raw[start:end]


def decode_wavedesc(raw):
    """Decode one full LECROY_2_2/2_3 waveform; reject unsupported layouts."""
    w=_payload(raw)
    if not w.startswith(b'WAVEDESC') or len(w)<346:
        raise ValueError('Missing or incomplete WAVEDESC descriptor.')
    def string(offset,n): return w[offset:offset+n].split(b'\0',1)[0].decode('ascii').strip()
    template=string(16,16)
    if template not in ('LECROY_2_2','LECROY_2_3'): raise ValueError(f'Unsupported template: {template}')
    if w[34:36]==b'\0\0': order='>'
    elif w[34:36]==b'\x01\0': order='<'
    else: raise ValueError('Unrecognized COMM_ORDER encoding.')
    def get(fmt,offset): return struct.unpack_from(order+fmt,w,offset)[0]
    comm=get('h',32)
    if comm not in (0,1): raise ValueError('Only BYTE or WORD transfer supported.')
    lengths=[get('i',i) for i in range(36,76,4)]
    if any(x<0 for x in lengths) or lengths[0]!=346 or sum(lengths)!=len(w):
        raise ValueError('Inconsistent descriptor or data block lengths.')
    if any(lengths[i] for i in (2,3,4,5,7,8,9)):
        raise ValueError('Unsupported auxiliary, sequence, RIS or secondary data arrays.')
    n=get('i',116); first=get('i',124); last=get('i',128)
    if n<8 or lengths[6]!=n*(comm+1): raise ValueError('Data count disagrees with data-array byte length.')
    if not 0<=first<=last<n or last-first+1<8: raise ValueError('Invalid valid-point bounds.')
    if (get('i',132)!=0 or get('i',136) not in (0,1) or get('i',140)!=0 or get('i',144)!=1
        or get('i',148)!=1 or get('h',316)!=0 or get('h',318)!=0 or get('h',322)>1):
        raise ValueError('Only complete unsparsed, unprocessed single-sweep transfers supported.')
    if string(196,48).lower() not in ('v','volt','volts') or string(244,48).lower() not in ('s','sec','seconds'):
        raise ValueError('Expected time in seconds and voltage in volts.')
    gain,offset,dt,t0=get('f',156),get('f',160),get('f',176),get('d',180)
    if not np.isfinite([gain,offset,dt,t0]).all() or gain<=0 or dt<=0:
        raise ValueError('Invalid waveform calibration.')
    begin=sum(lengths[:6]); dtype=np.dtype('i1' if comm==0 else order+'i2')
    adc=np.frombuffer(w,dtype=dtype,count=n,offset=begin)[first:last+1].copy()
    t=t0+np.arange(first,last+1,dtype=float)*dt
    v=adc.astype(float)*gain-offset
    rails=np.iinfo(dtype)
    return Waveform(t,v,adc,{'source_kind':'lecroy_binary','template':template,'transfer_type':'BYTE' if comm==0 else 'WORD',
        'byte_order':'big' if order=='>' else 'little','descriptor_length':lengths[0], 'transmitted_sample_count':n,
        'first_valid_point':first,'last_valid_point':last,'vertical_gain_v_per_count':gain,'vertical_offset_v':offset,
        'horizontal_interval_s':dt,'horizontal_offset_s':t0,'nominal_bits':get('h',172),
        'adc_endpoint_fraction':float(np.mean((adc==rails.min)|(adc==rails.max))), 'record_type':'single_sweep'})


def capture_existing(resource, *, channel=1, timeout_ms=120000, backend=None, transfer='BYTE', resource_manager=None):
    """Read an existing, manually captured/stopped waveform, not arm a trigger.

    Changes communication/transfer settings only; operator must configure scope.
    Dependency injection permits tests without PyVISA or a physical instrument.
    """
    if channel not in (1,2,3,4) or transfer not in ('BYTE','WORD') or timeout_ms<=0:
        raise ValueError('Invalid channel, transfer type, or timeout.')
    own=resource_manager is None
    if own:
        import pyvisa
        resource_manager=pyvisa.ResourceManager() if backend is None else pyvisa.ResourceManager(backend)
    rm=resource_manager
    try:
        scope=rm.open_resource(resource)
        try:
            scope.timeout=timeout_ms
            scope.chunk_size=1024*1024
            idn=scope.query('*IDN?').strip()
            if 'LECROY' not in idn.upper(): raise ValueError('Instrument is not identified as LeCroy.')
            scope.write('COMM_HEADER OFF')
            scope.write(f'COMM_FORMAT DEF9,{transfer},BIN')
            scope.write('COMM_ORDER HI')
            scope.write('WFSU SP,1,NP,0,FP,0,SN,0')
            scope.read_termination=None  # rely on GPIB EOI, not embedded newline bytes
            scope.write(f'C{channel}:WF?')
            raw=scope.read_raw()
            w=decode_wavedesc(raw)
            if w.metadata['transfer_type']!=transfer: raise ValueError('Scope did not return requested transfer type.')
            w.metadata.update({'resource':resource,'instrument_id':idn,'channel':channel,
                'retrieved_at_utc':datetime.now(timezone.utc).isoformat(),'acquisition_mode':'existing_trace_operator_configured'})
            return w,raw
        finally: scope.close()
    finally:
        if own: rm.close()


def save_capture(waveform, raw, folder):
    """Preserve the original transfer alongside calibrated samples."""
    folder=Path(folder); folder.mkdir(parents=True,exist_ok=True)
    binary=folder/'response.bin'
    if any((folder/name).exists() for name in ('response.bin','waveform.csv','capture_metadata.json')):
        raise FileExistsError('Capture already exists; choose a new directory.')
    with binary.open('xb') as stream: stream.write(raw)
    return save_waveform(waveform,folder)
