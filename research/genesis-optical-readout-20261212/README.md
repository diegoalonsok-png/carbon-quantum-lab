# GENESIS — Optical spin readout and persistent classical acquisition
Research annex, 2026-12-12. Proposed architecture, not an experimental result.

## Optical configurations
A: one 532 nm CW solid-state laser, gated by AOM, for initialization and conventional fluorescence readout at room temperature. NV− emits red fluorescence (ZPL 637 nm and phonon sideband); the laser is not the detector. Spin m_s=0 is brighter than m_s=±1. Conventional fluorescence generally requires many repetitions.
B: two wavelengths 532 and 594 nm for a validated spin-to-charge conversion (SCC) protocol, including shelving and ionization pulses; 594 nm charge discrimination is not automatically spin discrimination. See https://pmc.ncbi.nlm.nih.gov/articles/PMC10753810/.
C: narrow-linewidth tunable 637 nm resonant excitation at cryogenic temperature; auxiliary repump and possibly 642 nm ionization depending on protocol. Three wavelengths 532/594/637 nm also appear in a room-temperature register paper, for different functions. Number of laser sources is not number of qubits. Shared beams or sequential addressing require measured crosstalk. Two independent channels must resolve the joint outcomes; two separated uncoupled NVs do not implement an entangling gate.

## Detection and acquisition
Confocal objective, dichroic and rejection filters, APD/SPAD per channel, TTL pulse counter/time tagger, FPGA timing, CPU. Calibrate conditional distributions P(n|0), P(n|1) independently; classify by maximum likelihood, with uncertain outcomes flagged. Define logical 0=m_s=0 and 1=m_s=-1. Record raw timestamps, counts, basis, calibration ID, device ID, run UUID, firmware and software versions, temperature, error flags and decoded bits. The measurement stores a classical outcome, not amplitudes or phase. Joint readout confusion matrix required.
## Persistence and power cycle
Initialize → apply circuit → terminal optical readout → digitize → durable SSD write and checksum verification → power down quantum module → power on and reinitialize. Full machine power cycle is a separate validation condition; external controller and nonvolatile storage must survive. Use HDF5 raw and analyzed datasets; ROOT for event analysis; Qudi for experiment control; FPGA hardware adapter to be validated. For 50 nodes store independent run IDs centrally with local durable spool. No claim of coherent inter-node transfer.
## Validation
99.99% is a target, not a measurement. Separate readout fidelity, circuit fidelity and storage integrity. Repetition estimates distributions and cannot remove systematic errors. With zero failures, at least 29956 independent trials are needed for a one-sided 95% binomial lower bound of 0.9999. Track rejected trials and calibrations. No physical experiment performed here.
## References (publisher papers)
- Hopper et al., Spin Readout Techniques (2018), https://doi.org/10.3390/mi9090437 — https://pmc.ncbi.nlm.nih.gov/articles/PMC6187496/
- Shields et al., Efficient Readout (2015), https://doi.org/10.1103/PhysRevLett.114.136402
- Robledo et al., High-fidelity projective read-out (2011), https://doi.org/10.1038/nature10401
- Robust all-optical single-shot readout (2021), https://doi.org/10.1038/s41467-020-20755-3
- Individual control and readout of qubits in a sub-diffraction volume (2019), https://doi.org/10.1038/s41534-019-0154-y
- Modeling quantum volume using randomized benchmarking of room-temperature NV center quantum registers (2025), https://doi.org/10.1038/s41534-025-01164-0
- Qudi (2017), https://doi.org/10.1016/j.softx.2017.02.001
- CERN ROOT (1997), https://doi.org/10.1016/S0168-9002(97)00048-X
- ROOT petabyte storage (2009), https://doi.org/10.1016/j.cpc.2009.08.005
- Scientific data exchange HDF5 (2014), https://doi.org/10.1107/S160057751401604X
- HDF5 specification: https://portal.hdfgroup.org/documentation/hdf5/latest/_intro_h_d_f5.html
References establish components, not validation or endorsement of GENESIS by CERN.
