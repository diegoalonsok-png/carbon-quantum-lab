# HBN-P8/P9/P11 — Google AI review and repeated memory benchmark
8 December 2026 · Carbon Quantum Lab · TRL 2 · No fabricated device.

The supplied Google AI review endorses the effective four-spin density-matrix model, finite Gaussian control, signed dipolar model and Lindblad dissipator. It is an AI assessment, not independent laboratory validation. It does not provide an execution log establishing that Google ran the code. Corrections: for beta=90 degrees j is positive (3 nm: +1.923 MHz; 5 nm: +0.415 MHz). State positivity checks are not by themselves complete positivity proofs. The condition delta=160 MHz vs echoR=50 MHz is only a ratio of 3.2, not a demonstrated asymptotic hierarchy; omitted cross-tone dynamics need testing. The 99.29257% optimistic Bell overlap is not a universal fault-tolerance threshold or a proof that the quoted parameter targets are necessary. P8 reset stress is not repeated full computation.

## Reproduction
From repo root, with Python 3, torch, numpy, matplotlib:
- python validation/hbn_p8.py
- python validation/hbn_p9.py
- python validation/hbn_p11_repeat.py
- python validation/plot_p8_p9.py

## New P11 executed test
PyTorch 2.10 CPU, complex128. Compose a 256x256 superoperator from P8 finite effective exchange transfer, Pauli relaxation and ideal electron reset. Prepare Bell+ once; carry the entire four-spin density matrix between repetitions, including residual nuclear state. No fresh Bell preparation, no final phase refit per cycle, no inter-cycle readout, no new computation or CZ gates. The initial state is ideal, so P11 one-round-trip fidelity is not comparable directly with P8/P9 full preparation plus memory. Compare one round trip against P8 direct primitives, near-ideal 100 round trips against identity, trace preservation and positivity of sampled outputs. All checks passed locally.

Reference: r=3 nm, beta=90°, Aeff=5 MHz, residual ZZ fraction .01, T1e=100 us, T2e=38 us, T1n=1000 us, T2n=162 us, pSWAP=.001 per participating qubit per transfer, reset=1 us, extra reset phase flip=.0001 per nucleus. Optimistic: T2e=100 us, T2n=1000 us, reset=.25 us, pSWAP=.0001; no extra hold in either. Parameters are hypothetical and not a physical hyperfine or optical simulation.
 
| Round trips | Reference Bell overlap (%) | Optimistic (%) | Optimistic negativity |
|---:|---:|---:|---:|
|1|98.454896|99.696553|0.496968|
|10|85.995571|96.999735|0.470216|
|100|36.476968|73.546274|0.250345|
|1000|26.207888|25.202467|0|
|10000|26.213060|25.533960|0|

Reference 1.2 us/round trip, optimistic .45 us. Removing the extra reset phase-flip channel (not the reset itself, not a full idle control) yields 74.828065% at 100 trips and zero negativity at 1000. Two-qubit negativity is sum of absolute negative eigenvalues of partial transpose; maximum .5. Zero implies separability for two qubits within numerical accuracy. Bell overlap can oscillate from residual coherent phases; do not assume monotonically decaying overlap. Cannot conclude about an actual optical reset or universal channel fidelity. Full physical pulse, reset, readout, hyperfine and noise calibration still missing.

Next: distinguish storage-only, transfer-only and reset-specific losses with matched elapsed-time controls; calibrate a fixed correction on independent states; test arbitrary states with a reference and channel tomography; optimize selective and protected gates without inventing material parameters. A unitary cannot restore lost entropy. Repeated readout of unknown states is destructive unless a suitable non-demolition or error-correction protocol is implemented. All-diamond R14 remains independent.
