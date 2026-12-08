# GENESIS hBN–MOIRÉ PHOTONIC | Benchmark P0–P17
8 December 2026 — Carbon Quantum Lab — TRL 2. No fabricated processor, inter-defect Bell experiment or measured hBN–diamond interface. Independent of GENESIS DIAMOND R14.

## Execution and provenance
Original revalidation: 17 of 18 scripts completed, P14 timed out; 42-point shortened P14 rerun was not an exact reproduction. P0 not run separately. The earlier statement of 20 byte-identical outputs refers to files, not scripts; the external reviewer could not verify it with the received subset, so it is not an independent verification claim.
P14 parallel follow-up: 12 configurations × four checkpoints (1/10/100/1000 transfers), plus two refined 3-checkpoint runs, 54 total checkpoints, 256 trajectories each. Separate RNG per trajectory, deterministic across 1 and 4 threads in the tested case. Warm 32-trajectory benchmark: .038054 s vs .012758 s (2.98x); 12 main cases total 14.859 s excluding JIT compilation and refined cases. This completes the new P14 sweep, not the original RNG sequence. Joint correlated OU histories retained, no product of independent averaged channels, no renewed OU per cycle. Gaussian sigma=.2 width is already used; matching pulse width alone does not make P13/P14 bitwise identical. P14 OU acts during storage, advances through transfer gaps; effective SWAP, reset, independent damping and pulse-error proxies are not hardware.

## Numerical corrections from supplied external reviews
- P6: 300 configurations, 38 >99% Favg, 3 >99.9%; only six have spectator six-state checks. Maximum spectator_error (different metric from six-state worst case) at delta 10/40/80/160 MHz = 85.1003/10.9289/3.7880/.2542%. The .048518% six-state error is a selected case (5 nm, 160 MHz, R=16 MHz, Gaussian, T2=38 us), not a global bound.
- P7: reset=1 and hold=0 are identical by construction; matched elapsed-time control turns off only the extra phenomenological reset phase channel. No matched experimental laser exposure or optical reset dynamics. P7 Favg .95849 at hold 0, .91086 at 10 us, .62640 at 100 us. Reset series approaches .25 by 1000. P4 historical motor not P8.
- P13: selected refined Favg=.89538669045; MC_SE=2.2365007e-5 as fraction = .0022365 percentage points. This is sampling SE conditional on the noise model; not a hardware uncertainty or separate deterministic convergence proof. Equal area/duration Gaussian vs square peak-power scaling assumes same linear coupling and impedance, not measured heating.
- P16: one logical qubit, three data spins, phase flips only corrected; independent X errors remain logical faults. Syndrome readout errors and ideal final decode; no physical syndrome extraction timing, gate overhead or reset dynamics. 100 rounds 95.7173% is not a 100-clock Willow comparison.
- P17: effective unital Pauli memory, access fidelity per direction (average one-qubit), depolarizing factor (2F-1) per direction. Holds subtract 2*access*latency; transit noise is assumed included in F_access, not independently modeled. Diamond T1/T2 both assumed 1 s for illustrative scenario; no demonstrated interface. Local hBN T2=162 us motivated by Hahn experiment, T1 and access also assumed. Willow 1.1 us only time yardstick, not 40 gates or Google architecture simulation.

## P17 — matched wall-time, one round trip (mean channel fidelity %)
| Wall us | hBN | Diamond F=.95 | Diamond F=.99 | Diamond F=.995 |
|---:|---:|---:|---:|---:|
|11|96.7225|90.4996|98.0196|99.0046|
|44|90.5653|90.4983|98.0180|99.0029|
|110|81.2244|90.4956|98.0148|98.9997|
|1100|55.4753|90.4556|97.9673|98.9512|
Local latency .1 us, diamond 1 us per direction. Contrary to latest external review, diamond .99 exceeds local even at 11 and 44 us. At 110 us and ten round trips, diamond .995 gives 90.8917%, local 76.2338%. These are model outputs, not measurements. A 55.48% average channel fidelity does not prove all coherence vanished.

## P14 parallel selected checkpoints (correlation .9, 1 us spacing, dt=.1 us, seed 1701)
|Round trips|Idle Bell %|Square XY8 Bell %|XY8 negativity|
|---:|---:|---:|---:|
|1|80.7752|97.8275|.4782791|
|10|48.1498|80.8998|.3091970|
|100|26.7398|28.9422|0|
|1000|25.1798|25.1512|0|
Refined independent seed 1702, dt=.05 us, 10 trips: idle 42.8133%, square 80.9014%; sampling sensitivity differs across protected and idle cases. No global optimization or exact convergence claim.

## Next gate: P18
Define an actual small algorithm with 10/40/100 layers, gate durations, wall time and memory accesses; compare local and external storage with equal logical tasks, include finite transfer noise, real hyperfine tensor, syndrome extraction and optical reset/readout limitations. No universal fault-tolerance threshold from Bell overlap. M0–M4 experimental validation remains mandatory. External AI endorsements are not peer review or lab data.
