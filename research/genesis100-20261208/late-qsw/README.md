# C7–GENESIS DIAMOND — LATE / QSW numerical review package
Diego Alonso Kurilo | Carbon Quantum Lab | 2026-12-09

MODEL ONLY — TRL 2. Not peer reviewed. No device measurement or quantum advantage claimed.

Run `python late.py` with Python 3 and torch 2.10.0 CPU. The script overwrites results.json and prints a summary. `run.log` is the captured output. Seed 20261209 (screen), seed+123 (held-out tests). The earlier sequential replay is included separately for provenance; it is not a new physical replay. `python previous/replay.py` reproduces that separate model.

## Model
Effective 4x4 density matrix; hypothetical speed-dependent gate depolarisation, independent exponential phase damping, fresh reset mixture, two sequential Poisson readout channels with spectator-flip hazard. The four-outcome transition matrix K is the composition of effective circuit and readout. No full spin-1 Hamiltonian, microwave pulse shaping, optical charge dynamics, measured calibration, or true hardware timing is implemented. The QSW rule uses exp(-t/T2) >= .97 for gate time plus first mapping overhead only, not for the entire readout. Nuclear survival during the optical stage is represented by a hypothetical hazard, not proven. T2 must be measured with the actual control sequence. The short-pulse error formula and rates are chosen illustrative assumptions. A fresh reset model cannot detect reset carryover. State preparation and final encoding are simplified; encoding cost is assumed included in gate budget but its noise is omitted.

## Optimisation and statistics
63 combinations, 36 admitted; screening 100 jobs of 50 nodes per combination, choose minimum mean job completion among configurations with zero errors and zero inconclusives in screening. A job finishes at the last node. No global optimum or robust reliability from screening. Separate seed: 20,000 jobs per scenario. All four truths uniformly random independently. Each candidate truth accumulates log K[truth, observation]. Stop when best exceeds every rival by log(3*N/1e-5); pairwise likelihood ratios are nonnegative martingales under the true calibrated independent model; Ville inequality and union bounds over 3 rivals and N nodes bound incorrect acceptance by 1e-5. This does not bound abstention or survive model mismatch. Stop after 50 shots. Persistent fault is a job-local latent bit flip, not a time-resolved permanent device defect. Drift tests deliberately bypass admission for counterfactual failure analysis; qsw_admission=false means the controller should refuse the job if T2 is known. No online drift detector is demonstrated.

## Timing and evidence
The result is a sampled optimum on a coarse illustrative grid. Timings are sums, not measurements. A 245 us cycle comprises 5 init + 25 gates + 2*(5 mapping+100 probe) + 5 reset. CPU decode/storage assumed overlapped; no coupled event scheduler, electrical interlocks, DMA or hardware reset is executed by late.py. The event list is a logical protocol, not an instrument trace. Previous replay includes a separate queue model. Both need physical integration and measured parameters. Zero failures in 20,000 jobs implies a one-sided 95% binomial upper bound 1.49775e-4 under iid jobs, not 1e-5. An empirical 1e-5 bound with zero failures needs 299572 independent jobs. The model target is for deterministic four-state classification, not arbitrary quantum computations.

## Bibliographic anchors (not claims of integrated validation)
Wu et al. (2019), programmable two-qubit NV processor: https://doi.org/10.1038/s41534-019-0129-z
Shields et al. (2015), spin-to-charge readout: https://doi.org/10.1103/PhysRevLett.114.136402
Balasubramanian et al. (2009), isotopic engineering: https://doi.org/10.1038/nmat2420
Reviewer should independently verify each DOI and scope; none supplies the assumed timing/rates used here as a calibrated set.