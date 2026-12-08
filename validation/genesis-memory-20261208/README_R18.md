# R18 — finite RF + Bayesian syndrome decisions (2026-12-08)

MODEL ONLY / TRL 2; no experimental data. Reuses archived R16 pulse controls and Hamiltonian. Run in this folder with NumPy, SciPy and CPU PyTorch:

```sh
python genesis_r18_rf.py
python genesis_r18_sensitivity.py
```

The two scripts regenerate full JSON results, including syndrome mappings. The archived CSVs contain every primary fidelity from the local runs (630 + 216 rows), rounded to seven decimal places in fidelity units, not exact original JSON bytes. No new independent validation is implied by archival. The original local ZIP remains a separate artifact (SHA256 9ccfc04a3603c3441bfdf9b192954a3108b94ec9a4bfdde4f6bdcbe0dca60476).

Model: one logical phase-error-protected qubit encoded in three nuclear spins (15N and two 13C); one electronic NV ancilla. 50 intervals × 148 us, finite RF pi pulse 10 us at 50 kHz Rabi, ideal addressing and electron decoupling, independent Gaussian detuning refreshed per interval, assumed baseline T2 20 ms and residual T2 100 ms. No fully accounted optical/control latency, no physical hybrid interface, no hardware performance claims. Optical dwell is an effective phase-noise parameter rather than laser pulse duration.

At 5 ns proxy and 0.1% readout error, minimum entanglement fidelity across tested XY4 amplitude/control cases with correction every 25 intervals is 97.52182%; at 20 ns it is 97.02108%. Four syndrome readings over 50 intervals. The MAP policy offers no additional gain for the primary grid; in the smaller sensitivity sweep at 5% readout error it improves minimum from 95.74065% to 96.62311% for XY4/25. The 99% robust goal remains open.

R19: isotope-specific RF and crosstalk, time-matched physical overhead, correlated noise and decoder calibration; do not claim two protected logical qubits with four physical spins.
