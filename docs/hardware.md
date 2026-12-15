# LeCroy LC-series hardware adapter (experimental)

Supported candidate instrument: LC534AL, full WAVEDESC transfer, single-shot raw voltage trace. Decoder supports BYTE and WORD for LECROY_2_2 and 2_3 layouts; both are fixture-tested, not live-certified. Original acquisition used BYTE, high-byte-first, GPIB and `C1:WF?`.

## Prerequisites

Install a VISA implementation compatible with the GPIB interface (e.g. NI-VISA with the appropriate GPIB driver), then install `.[hardware]`. PyVISA itself does not install the system driver. To list instruments run `pyvisa-info` or in Python use `import pyvisa; rm = pyvisa.ResourceManager(); print(rm.list_resources()); rm.close()`.

On the scope choose real-time single-shot, not RIS, sequence, averaging, or peak detect. Set input coupling, bandwidth and scale appropriately, verify the sample rate and memory depth, capture a trace and stop acquisition. Do not assume the nominal bandwidth eliminates aliasing; external signals above Nyquist may fold into the measured band. For an 80 MHz beat, the entire analysis band must fit below Nyquist. The adapter only changes transfer settings, not trigger, input or sample-rate configuration; settings are not restored automatically. It does not guarantee freshness of a displayed trace. Record actual acquisition conditions separately.

## Transfer details

The adapter queries identification and requests a definite-length IEEE 488.2 binary response, with no sparsing and full trace length. It checks the block size, descriptor and array lengths, template, byte order, count, valid point range, units, single-sweep mode and calibration. It refuses unsupported auxiliary arrays, processed/interleaved/segmented traces and partial transfer offsets. User text is skipped. The valid-point range is retained and its original indices determine the time axis.

A successful capture saves `response.bin` unchanged, `waveform.csv` (time, voltage, signed raw counts), and `capture_metadata.json`. The latter includes the instrument identification and retrieval time; retrieval time is not trigger time. The endpoint fraction is a rail-saturation diagnostic, not proof of absence of analog clipping. WORD transfer does not imply native 16-bit resolution. Review instrument metadata locally before sharing.

## First hardware acceptance test

1. Use a known stable electrical reference signal, not an unknown laser linewidth. Confirm its voltage, sample interval, and frequency against independent readouts.
2. Use a small record first. Capture into a new local directory. Save the original response and query `TMPL?` on the scope to verify the actual descriptor version.
3. Replay the saved binary with `dshi-lab decode`. Compare calibrated values and timing to scope/exported data. Verify valid point bounds and check for clipping.
4. Try a long record and confirm timeout/transfer behavior. Acquire two distinct traces manually and verify that binary responses differ. A synthetic fixture is not sufficient to certify live hardware behavior.
5. Only then use the pipeline for experimental beat measurements.

## References

- LeCroy, *9300 & LC Series Oscilloscopes Remote Control Manual*, LCXXX-RM-E Rev P (September 2001), chapter 4, WAVEFORM_SETUP command and Appendix B: https://cdn.teledynelecroy.com/files/manuals/lc_rcm_revp.pdf
- LeCroy, *LC Series Color Digital Oscilloscopes Operator's Manual*, LCXXX-OM-E Rev K (December 1999), chapter 7 and Appendix A.
- Actual scope firmware/template may differ. Confirm with instrument `TMPL?` before claiming compatibility.
