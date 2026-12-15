"""Calibrated time-domain waveform and portable, hardware-free CSV I/O."""
from dataclasses import dataclass, field
from pathlib import Path
import csv
import json
import numpy as np

@dataclass
class Waveform:
    time_s: np.ndarray
    voltage_v: np.ndarray
    raw_adc: np.ndarray | None = None
    metadata: dict = field(default_factory=dict)

    def __post_init__(self):
        self.time_s = np.asarray(self.time_s, dtype=float)
        self.voltage_v = np.asarray(self.voltage_v, dtype=float)
        if self.time_s.ndim != 1 or self.time_s.shape != self.voltage_v.shape or len(self.time_s) < 8:
            raise ValueError('Expected at least eight paired time and voltage samples.')
        if not np.isfinite(self.time_s).all() or not np.isfinite(self.voltage_v).all():
            raise ValueError('Waveform values must be finite.')
        d = np.diff(self.time_s)
        dt = np.median(d)
        if dt <= 0 or not np.allclose(d, dt, rtol=1e-5, atol=0):
            raise ValueError('Waveform timestamps must be uniform and increasing.')
        if self.raw_adc is not None:
            a = np.asarray(self.raw_adc)
            if a.shape != self.time_s.shape or not np.isfinite(a).all() or np.any(a != np.rint(a)):
                raise ValueError('ADC counts must be integer-valued and match waveform length.')
            self.raw_adc = a

    @property
    def sample_rate_hz(self):
        return 1.0 / float(np.median(np.diff(self.time_s)))

    def summary(self):
        return {'sample_count': len(self.time_s), 'sample_rate_hz': self.sample_rate_hz,
                'sample_interval_s': 1/self.sample_rate_hz, 'record_span_s': float(self.time_s[-1]-self.time_s[0]),
                'nyquist_hz': self.sample_rate_hz/2, 'mean_voltage_v': float(np.mean(self.voltage_v)),
                'ac_rms_voltage_v': float(np.std(self.voltage_v)), 'peak_to_peak_v': float(np.ptp(self.voltage_v))}


def load_csv(path):
    """Accept canonical columns or the historical LeCroy notebook CSV header."""
    path = Path(path)
    with path.open('r', encoding='utf-8-sig', newline='') as stream:
        header = [s.strip() for s in next(csv.reader(stream))]
        aliases = [('time_s', 'Time(s)'), ('voltage_v', 'Voltage(V)'), ('raw_adc', 'Raw_ADC')]
        cols=[]
        for i, names in enumerate(aliases):
            matches=[j for j, name in enumerate(header) if name in names]
            if len(matches)>1 or (i<2 and not matches):
                raise ValueError(f'Missing or ambiguous CSV column: {names}')
            if matches: cols.append(matches[0])
        a=np.loadtxt(stream, delimiter=',', usecols=cols, ndmin=2)
    return Waveform(a[:,0],a[:,1],a[:,2] if len(cols)==3 else None, {'source_kind':'csv'})


def save_waveform(waveform, folder):
    """Write lossless-enough CSV and separate metadata; refuse to overwrite a capture."""
    folder=Path(folder); folder.mkdir(parents=True, exist_ok=True)
    path=folder/'waveform.csv'; meta=folder/'capture_metadata.json'
    if path.exists() or meta.exists(): raise FileExistsError('Capture already exists; choose a new directory.')
    arrays=[waveform.time_s,waveform.voltage_v]; names=['time_s','voltage_v']; fmt=['%.17g','%.17g']
    if waveform.raw_adc is not None:
        arrays.append(waveform.raw_adc); names.append('raw_adc'); fmt.append('%d')
    with path.open('x') as stream:
        np.savetxt(stream,np.column_stack(arrays),delimiter=',',header=','.join(names),comments='',fmt=fmt)
    with meta.open('x') as stream:
        json.dump({'capture':waveform.metadata,'waveform':waveform.summary()},stream,indent=2,allow_nan=False)
    return path
