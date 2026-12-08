# HBN-P1 — Response to Meta AI audit (2026-12-07)
Audit provided by the author, not peer review. Overall 4/10, TRL 2; base physics 7, mathematics 7, references 8, optical control 3, inter-defect entanglement 2, scaling 2. No experimental upgrade.
## Corrections and priorities
- Gao et al. https://doi.org/10.1038/s41563-026-02805-1: local electron–13C entanglement, 38 us with dynamic decoupling, not gate T2; audit reports 0.89 Bell under pseudo-pure approximation, not an unconditional full mixed-state Bell fidelity. Hahn echo 148 ns is not free Ramsey coherence. Do not transfer these parameters between spin species.
- Gao et al. https://doi.org/10.1038/s41586-025-09258-7: electron/nuclear control and coexistence of S=1, S=1/2. Distinguish species and leakage.
- Su et al. https://doi.org/10.1038/s41563-022-01303-4: UV ~300 nm color centre, not demonstration of spin control. Moire has two interfaces, reconstruction, possible supermoire; nominal pairwise period only. No deterministic placement.
- Need measured optical homogeneous and inhomogeneous linewidths, spectral diffusion, Stark tensor, photon counts, readout contrast, Raman matrix elements, gate-compatible coherence. Off-resonant absorption is not gate crosstalk; include AC Stark, Raman and ionization.
## Executed Python screening
Code validation/hbn_moire_photonic_p1.py, six sanity checks passed locally. Conditional ideal secular Ising, independent pure dephasing, angular factor 1-3cos²(beta) where beta is angle between separation and field, NOT twist angle. Zero at 54.7356 degrees; in-plane separation + perpendicular B gives +1, subject to g anisotropy. Flip-flops only negligible when detuning sufficiently exceeds exchange/dipolar terms. T1 factor computed separately, not combined fidelity. Exchange, hyperfine, anisotropic g, T1 Lindblad, correlated noise, leakage and SPAM still missing.
Graph-state fidelity at beta=90 degrees:
| r nm | gate us | Tphi=.148 us | 1 us | 10 us | 38 us |
|---|---|---|---|---|---|
|3|0.2600|0.343739|0.784145|0.974498|0.993192|
|5|1.2038|0.250147|0.422539|0.889801|0.969061|
|10|9.6302|0.25|0.250033|0.477300|0.788666|
Here .148 us is a sensitivity scenario based on Hahn echo, not calibrated gate Tphi. Average gate fidelity for this specific dephasing-only channel is (4Fgraph+1)/5; graph infidelity is not directly comparable with surface code threshold. At 3 nm and 38 us Favg=0.994554, still missing all other errors.
Simultaneous X pi pulses on both spins invert ZI and IZ but leave ZZ unchanged; ideal echo cancels quasi-static single-spin detuning without cancelling Ising interaction. Single-spin echo cancels ZZ. Finite pulse duration, quantum bath and noncommuting terms not simulated. Must test with microwaves first, then Raman.
Poisson random placement example rho=1 defect/um², not measured here: at twist 3 degrees, nominal 50477.6 cells/um², occupied fraction 1.981e-5 (0.001981%). Need actual placement and activation yields. Sparse pair-first device instead of full array.
Reset model (1-p)^N, independent irreversible per-reset survival loss; 99% survival after 1000 resets requires p<=1.00503e-5; coherent error/correlation may violate this model.
## Gates
P0 identify spin and optical transitions; P1 map moire registry vs disorder; P2 optical Rabi/Ramsey or retain hybrid reference; P3 tomography of spectator; P4 two distinct electrons, Bell witness lower confidence bound >0.5 (failure to certify is not proof of separability), target >=0.9; P5 memory reset vs idle; P6 repeat 4Q cycle. Stop/redirect on failures. No scaling claim. Do not merge with diamond.
## Open work
Full bibliographic metadata; actual geometry and placement; finite-pulse open-system Hamiltonian incl hyperfine, exchange, g tensors, leakage, SPAM; calibrated optical model; lab measurements. No independent experimental validation.
