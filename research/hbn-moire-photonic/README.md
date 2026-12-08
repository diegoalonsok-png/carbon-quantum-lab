# HBN-P2 — Research protocol and technology bridge
Version 2026-12-07. Diego A. Kurilo / Carbon Quantum Lab. TRL 2; no fabricated dimer. Meta AI baseline audit 4/10, not peer review.
## Aim
Test whether twisted hBN modifies the optical and spin resonance of two carbon-related defects and supports independently addressed entangling gates at 300 K. Compare untwisted controls; target r=3–10 nm independent of nominal moire pitch. Two electrons first, two 13C memories only after verification.
## Tracks (separate)
- GENESIS DIAMOND R14: all-diamond baseline unchanged.
- C7 HYBRID: external graphene/diamond coherence result; screen hBN spacers 2–10 nm, bare and spacer-only controls; T1/T2, optical contrast, photon counts, charge stability. Target proof of concept, no automatic TRL upgrade.
- C7 hBN DIMER: Plan A optical readout/pumping + MW control + measured local spin-frequency tuning; Plan B exploratory Raman, no presumption of useful Lambda. M1 moire electrostatics and registry; M2 single-defect spectroscopy and spectator tomography; M3 two-defect entanglement; M4 memory reset survival and repeatable cycle.
- C7 MOIRE TMD: exploratory optical interface; exciton localization is not coherent transduction.
## Model and stop criteria
See [HBN-P2 page](../../site/genesis-hbn-moire-photonic.html) and [executed screening](../../validation/hbn_dimer_p2.py). Signed angular dipolar term, thermal symmetric Lindblad rates and independent pure dephasing. T1/T2 are scenario values, not gate measurements. No self-consistent elastic/electrostatic model yet; only one harmonic Laplace proxy. No useful registry correlation: drop moire addressing; no optical Rabi: retain Plan A; no separately addressed Bell witness lower confidence bound >0.5: no scaling; memory reset fails: redesign. Targets: spectator error <=0.001, Bell fidelity >=0.9; not universal thresholds. 
## References (short-form author citations)
1. Scholten, S. C. et al. Multi-species optically addressable spin defects in a van der Waals material. Nature Communications 15, 6727 (2024). https://doi.org/10.1038/s41467-024-51129-8
2. Stern, H. L. et al. A quantum coherent spin in hexagonal boron nitride at ambient conditions. Nature Materials 23, 1379–1385 (2024). https://doi.org/10.1038/s41563-024-01887-z
3. Gao, X. et al. Single nuclear spin detection and control in a van der Waals material. Nature 643, 943–949 (2025). https://doi.org/10.1038/s41586-025-09258-7
4. Gao, X., Dikshit, S., Ge, Z., Vaidya, S., Xie, Z., Ju, P. & Li, T. Room-temperature quantum entanglement in a van der Waals material. Nature Materials, online 4 Dec 2026; volume/pages not verified. https://doi.org/10.1038/s41563-026-02805-1
5. Kim, D. S. et al. Electrostatic moiré potential from twisted hexagonal boron nitride layers. Nature Materials 23, 65–70 (2024; online 2023). https://doi.org/10.1038/s41563-023-01637-7
6. Su, C. et al. Tuning colour centres at a twisted hexagonal boron nitride interface. Nature Materials 21, 896–902 (2022). https://doi.org/10.1038/s41563-022-01303-4 — UV colour centres, not the visible spin defect.
7. Gale, A. et al. Twist-controlled modulation of quantum emitters in hexagonal boron nitride. Science Advances 12(25), eaec0101 (2026). https://doi.org/10.1126/sciadv.aec0101 — optical emitter modulation, not proof of spin addressability.
Full author lists remain to be collated for entries using et al.
