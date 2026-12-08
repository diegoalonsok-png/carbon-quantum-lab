# GENESIS hBN–DIAMOND 4Q — Technical consolidation
2026-12-08 · MODEL ONLY · TRL 2 · No fabricated or measured device.

## Frozen scope
Two hBN electron-spin data qubits and two diamond 13C nuclear memories, four physical qubits maximum. Any coherent ancillary spin counts toward this limit. Target 300 K. Circuit depths 10, 40, 100 (stress only); 40 is a Willow-inspired benchmark, not a universal gate count. No 1000-transfer requirement. Storage is selective, not mandatory after every gate.

## Historical checkpoint
Preserve P0–P20 unchanged. Published P18/P19-M/P20 archive reports 1329 cases and 1224 independently rerun P19-M/P20 cases; see validation/hbn_p19_p20_recheck.json. P20 phase-only reported 99.694%, not a full-system fidelity. Three-path coding must not be claimed as implementable within the two-data/two-memory allocation without a resource proof. P19/P20 metrics and noise assumptions must remain distinct.

## Acceptance tests
1. Reproduce original scripts and CSVs without changing historical results.
2. Account for all physical degrees of freedom; derive a realizable interface Hamiltonian, including electron–nuclear energy mismatch and control fields.
3. Simulate CPTP evolution with finite pulses, thermal detailed balance, T1/T2, correlated noise and transfer latency.
4. Test arbitrary two-qubit states, Bell coherence, process fidelity, leakage and readout/reset. Compare against identical idle baseline and report uncertainty.
5. Compare selective storage policies for depth 10/40/100; use Grover and Deutsch–Jozsa as small demonstrations, not quantum advantage.
6. Distinguish Pauli-frame tracking, error detection and actual correction. Two memories cannot provide general correction of arbitrary errors on two data qubits.
7. Report conditional and unconditional success, including heralding and failures. No scaling or experimental claims.

## Stop conditions
If the physical interface needs a fifth coherent qubit, redesign or explicitly reject the 4Q implementation. If transfer plus storage plus recovery is worse than idle, do not use memory for that interval. If reset damages stored coherence, redesign before further integration.

## External technical review
Request independent criticism of physical feasibility, resource counting, Hamiltonian, noise models, fidelity definitions, reproducibility and falsifiable room-temperature experiments. Separate numerical verification from experimental validation. No peer-review claim.

## Status
This is a consolidation protocol, not a new numerical run. New local P21/P22 results are not yet archived or independently reproduced.
