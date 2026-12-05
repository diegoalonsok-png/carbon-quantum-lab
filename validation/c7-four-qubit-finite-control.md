# Four-qubit finite control — supplementary reference (MODEL ONLY)
5 December 2026. Coherent projected ZZ reference, not a new scientific baseline or deposit. Four electron-qubit states, with synthetic couplings in edge order (01,02,03,12,13,23) of (55,3,-4,2,1,-55) kHz. Static local offsets (20,-10,15,-20) kHz scaled by 0, 1 and 2. Four free segments and four sets of rectangular X pulses, with ZZ and detuning active during pulses. Assumes individually selectable simultaneous drives. The target is the ZZ entangler on spins 0 and 1 (locally equivalent to CZ), identity on spectators. Fidelity is averaged over the entire 16-dimensional computational space.

Run from repository root:
`OPENBLAS_NUM_THREADS=1 python validation/c7_four_qubit_finite_control.py > /tmp/c7-four-qubit-finite-control.json`

Local run: NumPy 2.3.5, SciPy 1.17.0, 39 cases. Ideal echo, isolated target, zero pulse duration, sign cancellation and unitary bounds passed. Maximum unitarity error 2.69e-13. Selected results at offset scale 1:

| Pulse duration (ns) | Amplitude error | Average coherent fidelity |
|---:|---:|---:|
| No echo | 0% | 0.268253601 |
| 50 | 0% | 0.999812194 |
| 50 | 1% | 0.993632824 |
| 50 | 3% | 0.947935881 |
| 200 | 0% | 0.996989093 |
| 200 | 1% | 0.989495775 |
| 200 | 3% | 0.941587680 |

These are synthetic conditional comparisons, NOT predicted C7 fidelity, experimental evidence, calibrated noise, or a hardware control protocol. No T1/T2, charge kinetics, full spin-1 leakage, hyperfine, realistic selective pulse bandwidth, or correlated environmental noise. In this example, drive calibration dominates the coherent error at 50 ns. Next step: combine finite controls with the existing dissipative reference and evaluate realistic addressability before drawing device conclusions. Existing four-qubit echo and charge models remain untouched.
