# CQ-C4-REVIEW01 — Consolidated monolithic-diamond research review
Date: 2026-12-02. Editorial consolidation and arithmetic audit of archived summaries, not a new PyTorch run.

## Preserved research
- v1.5 · CQ-DIAMOND02: 135 reported evaluations; [source](diamond_v15.py); [summary](results/cq-diamond02-summary.json).
- v1.6 · CQ-DIAMOND03: 6075 reported evaluations; [source](diamond_v16.py); [summary](results/cq-diamond03-summary.json).
- v1.7 · CQ-DIAMOND04: 324 reported evaluations; [source](diamond_v17.py); [summary](results/cq-diamond04-summary.json).
- v1.8 · CQ-C4-01: 189 reported evaluations; [source](c4_prototypes.py); [summary](results/cq-c4-01-summary.json).

The preferred structural-carbon candidate within CQ-C4-01 is C4-C: 2 µm long, 200 nm wide, 100 nm thick, NV clearance 150 nm, return offset 2 µm. At 300 K in the adverse scenario: 25 nA, 84.91 µs T2, ideal AC sensitivity 8.64 nT/√Hz, field projection 12.60 nT, 11.77 s to SNR 5. These are conditional model outputs. The model uses an effective sp² fraction of 1 in the conductor, not an atomistic demonstration or process specification.

## Comments and limits
- Do not rank C3 versus C4 directly from their published times: resistivity, environmental noise, return geometry and scenario assumptions differ.
- The nine C4 summary current and acquisition-time calculations were independently checked from archived parameters using ordinary arithmetic. Maximum relative residual in time: 5.56e-16. This checks consistency only, not physical validity.
- To reach SNR 5 in 1 s, C4-C would need a projected AC field of 43.22 nT at unchanged sensitivity, or approximately 85.76 nA if field scales linearly and coherence is unchanged. At 10 mV that means total resistance at most 116.61 kΩ, already below the adverse contact resistance of 300 kΩ. Thus raising the current alone is not feasible within those assumed constraints.
- At fixed 25 nA the ideal sensitivity target is 2.52 nT/√Hz. Alternatively, 12 equivalent independent NV sensors observing the same AC signal could theoretically reach the target, assuming independent noise, equal coupling and simultaneous readout. Neither route has been demonstrated.
- Next: one shared C3/C4 uncertainty model, closed return path, anisotropic sp² conductivity, contact resistance, crystal damage and NV charge stability; package and optical losses. Confirm before adopting geometry changes.
- C4 is a sensor research concept, not a fabricated chip or fabrication-ready layout. Preserve ABC and boron-doped alternatives. No Zenodo change.

[Machine-readable audit](results/cq-c4-review01.json).
