# Design supplement v1.2 — technical review and evidence register
2 December 2026 · Carbon Quantum Lab · Editorial review, not a new Zenodo deposit.

The author-supplied supplement extends the v1.1 design with risk, sensitivity, thermal, optical and multiplexing estimates. The reported base DOI is 10.5281/zenodo.24736372; external metadata and file inventory remain unverified. The reference design remains unchanged.

| Topic | Review |
|---|---|
| Failure budget | ABC 32%, hBN 24%, alignment 14%, implantation 11%, EBL dose 10%, contacts 9% sum to 100%; ABC and hBN account for 56% of the assumed allocation, not measured failures. The claimed yield change from 10.7% to 19.4% requires the original correlated model, assumptions, seed and uncertainty. |
| Gate sensitivity | CQ-ES03 independently enumerates ideal fields at ±5% thickness and ±10 mV voltage error. The supplement's ±0.02 V/nm field margin and associated gap/current/coherence changes are not established without a coupled model. Use E for electric field; D in SI is displacement (C/m²), not V/nm. |
| Thermal | 10 mV × 14.1 nA = 141 pW = 0.141 nW, not 0.14 pW. 0.3 K cryogenic and 298–300 K model regimes must be distinguished; no integrated temperature has been measured. CQ-OPTTH01 checks hypothetical local linear thermal margins, not cooling capacity or thermal dependence of gap/coherence. |
| Crosstalk | At 2 µm, 6.8% microwave and 2.9% optical interference are assumed anchors. Normalised exponentials C(d)=C(2) exp(-(d-2)/L), L=3.5 or 2 µm respectively, generate conditional values at larger distances. They are not measured cross-talk or proof of two-qubit gate fidelity. |
| Optical budget | Collection fractions 28%, 55%, 62%, filter transmission 78%, QE 65% and 30 emitted photons per readout are assumed. At 10% contrast and zero background, paired Poisson calculation gives 4462, 2272, 2015 pairs to reach SNR 10. The 30-photon assumption needs calibration. |
| Multiplexing | Confocal 25 × 10 ms = 250 ms ideal dwell only; camera 10 ms per frame is a target, not equivalent SNR, a full T2 experiment or measured timing. SNSPD array remains a future candidate. |
| Risk and comparisons | The reported probabilities and platform figures are provisional. No comparable measured performance or quantum advantage has been established. Three prototypes with two passing can serve as a pilot milestone, not a statistical demonstration of manufacturing yield. |

## Numerical record
- [CQ-ES03](results/cq-es03.json): 405 ideal electrostatic scenarios, 5 geometries. Worst-case objective reduced by 4.70–7.79%; 20/20 nm lowest absolute objective among candidates. No design replacement.
- [CQ-OPTTH01](results/cq-optth01.json): 108 optical and 81 thermal scenarios. 34/81 meet a hypothetical 50 mK local rise limit. Not a probability.
- [CQ-REPRO-01](results/cq-repro-01.json): archived numerical consistency checks and synthetic data audit.
- 2026-12-02 editorial cross-check: independently evaluated stored gate voltages over all 405 combinations and recomputed all 189 optical/thermal formula combinations; stored objective and reference values agree (gate objective absolute residual < 3e-17 V/nm). This is arithmetic verification, not a new PyTorch training run or experimental validation.

Next: calibrated optical counts, thermal conductance/cooling curves, coupled electrostatic/transport model, geometry-dependent interference, uncertainty and multiobjective selection. No new Zenodo version has been deposited by this update.
