# Scientific corrections and revision traceability

8 December 2026 — R65.1

- ME-017: two electronic NV spins with unresolved fluorescence are a historical comparator; the reference architecture is two nuclear computational spins with an electronic ancilla.
- ME-018: symmetric optical-emission estimates are superseded by asymmetric Poisson-Markov response. At 0.5 ms / 15 reads the mean correctness changes from 0.9999554269 to 0.9995132014. The fastest tested fixed-q setting meeting the joint target is 0.75 ms / 15 reads; illumination-dependent q fails the target throughout the sweep.
- ME-019: the spectral search includes all 32 ground-to-excited transitions, not just matched pairs. Ideal selection rules do not guarantee selectivity under real perturbations.
- ME-020: average gate fidelity, classical majority accuracy and readout correctness are separate quantities. Trace preservation requires the Choi marginal, and numerical rounding to unity does not prove zero failure.

Official web records: https://diegoalonsok-png.github.io/carbon-quantum-lab/site/mathematical-errata.html#ME-017 and https://diegoalonsok-png.github.io/carbon-quantum-lab/site/scientific-audit-log.html#modular-register-20261208 . No existing deposited record is modified.
