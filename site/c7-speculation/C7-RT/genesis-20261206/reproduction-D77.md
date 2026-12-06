# D7.7 reproduction record — 2026-12-06

MODEL ONLY · TRL 2 · zero fabricated or measured C7 devices.

The archived audit.py was rerun in a separate extraction of C7_D77.zip with OPENBLAS_NUM_THREADS=1, NumPy 2.3.5 and SciPy 1.17.0, seed 6120612. All eight original archive checksums passed. Three unit tests passed. All three reproduced mean fidelities matched archived values exactly.

| Geometry | Mean fidelity | Interaction time (µs) |
|---|---:|---:|
| Axial | 0.9887633192651166 | 0.5739166134456765 |
| Lateral | 0.9883111583694764 | 0.6091334329992413 |
| Compact | 0.9846182550649372 | 0.4874624306137379 |

The model is an isolated secular spin-1 pair, with assumed 200 MHz differential detuning, ideal sample-dependent phase correction and no finite MW pulses, nuclear or thermal noise. No robust 0.999 target achieved. This reproduction is not an independent physical validation. Full source archive transfer remains pending.
