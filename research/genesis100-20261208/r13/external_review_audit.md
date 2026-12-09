# External technical audit — EN 1.3 research supplement
Carbon Quantum Lab | Diego Alonso Kurilo | 9 December 2026
MODEL ONLY — TRL 2. English technical summary of the user-supplied AI assessment, not peer review. Original Spanish assessment preserved separately.

| Claim | Assessment | Required action |
|---|---|---|
| Archived replay and fresh seed | Reported reproducible; sampled optimum shifts from 25 to 20 us | Freeze candidate times before held-out hardware experiments |
| K=P R | Row-stochastic 4x4 model | Measure 4x5 outcome matrix including rejection/charge loss |
| QSW | 30.459207 us at assumed T2=1 ms; 36/63 admitted | Measure sequence-dependent coherence and optical-stage survival separately |
| Gate error | Inverse-square duration penalty hypothetical; encoding noise omitted | RB/interleaved RB and pulse calibration |
| Nuclear survival | Constant hazard hypothetical | Measure q(t,power,field alignment,charge state) |
| LLR | Ville/union bound valid under exact conditional likelihood | Held-out calibration and drift safeguards |
| Timing | 245 us arithmetic consistent; DMA overlap assumed | Measure acquisition-to-storage latency |
| Zero failure bound | 299572 iid zero-failure jobs for upper 95% bound 1e-5 | Do not treat simulations as hardware data |
| Persistent/common-mode faults | Critical unresolved vulnerability | Reset carryover, alternating known-answer tests and bank correlation |
| Photon detection | 100/20 kcps hypothetical; dead time and afterpulsing omitted | Characterize actual detector linearity |
| DOI anchors | Auditor reports correct scope: Wu 2019, Shields 2015, Balasubramanian 2009 | Do not transfer parameters as calibrated device inputs |

Classical baseline: independent two-qubit registers remain efficiently simulable; no quantum computational advantage demonstrated. Instrumentation/metrology is a candidate application, not validated utility.
Decision: conditional GO for one-node characterization; NO-GO for fifty nodes until G1–G4 and justified application. EN only; NN excluded. No physical measurements supplied.