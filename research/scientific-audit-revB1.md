# Carbon Quantum Lab — Scientific audit / Revisión científica B.1
Diego A. Kurilo · Buenos Aires, Argentina · 2026-12-01
Public research note; not peer reviewed. No fabricated integrated device or experimental results are claimed. Original Rev A manuscripts remain unchanged.

## Scope / Alcance
The author proposes an ambient-temperature hybrid diamond NV / ABC trilayer graphene device with dual graphene gates and external classical machine learning. The ABC design in the two Rev A manuscripts is not identical to the separate three-independent-monolayer architecture currently described on the site. Neither is a validated fabrication release. Keep both as distinct design branches. The ABC stack comprises five graphene monolayers in total, including the two electrodes.

## Quantitative corrections / Correcciones cuantitativas
- Nominal stack: four 10 nm hBN layers + five 0.34 nm graphene monolayers = 41.70 nm, excluding contacts. This is a nominal geometric convention, not a thickness measurement.
- With a channel electrostatic potential assumed 0 V and gates +/-3 V, the ideal field in each 10 nm gate dielectric is 0.3 V/nm. The full 6 V is across two dielectric gaps, not one. This is not the actual field in the diamond or a determination of charge neutrality. Distinguish E, displacement D=epsilon0*epsilon_r*E, and screened interlayer potential. Conductive lower gate can screen the NV; finite geometry, fringe fields, traps and charge noise require independent modelling.
- 89.6 meV is traceable to the nominal CQ-H01 archived model (89.604655 meV at 298 K, imposed Uext=0.2 eV, assumed epsilon=2.5); this is a record cross-check, not an independent rerun or experimental validation. The separate historical 88.3 meV value still has unresolved provenance. 14 nA and T2=168.2 microseconds are unvalidated model outputs; no performance claim.
- A 100 nm square implantation opening at 1e11 ions/cm² corresponds to a mean 10 incident ions (7.85 for a circular 100 nm diameter opening), not one guaranteed NV. Conversion yield, depth straggle, alignment and optical single-defect verification are required.
- A single NV is a spin qubit, not a transistor. The ABC channel is a field-effect transistor candidate. One NV is not a universal scalable QPU, nor evidence of quantum acceleration of PyTorch. T2 from a specified pulse sequence is not a guaranteed memory lifetime.
- 637 nm is the NV-negative zero-phonon line; room-temperature readout normally collects a broader fluorescence band. 2.87 GHz is the approximate zero-field splitting, not a fixed resonance under arbitrary field/strain/temperature.
- A 300 C post-transfer ceiling is a proposed process constraint, not a universal ABC-to-ABA transition temperature. Raman/AFM acceptance thresholds require calibration. No guaranteed zero bubbles or fabrication yield.
- Lot USD 15,000–25,000, 10 attempted devices, 10–12% yield: expected 1–1.2 functional devices; expected cost per functional device USD 12,500–25,000, excluding control system. Original USD 1,500–2,500 is cost per attempted device. Assuming independent yields, zero-good-device probability is 0.9^10 to 0.88^10 (about 35–28%). All prices, tool reuse percentages, fab costs and 2032 forecasts lack supplier validation. Do not present USD 7,500–8,500 as a validated system budget.
- PyTorch training on synthetic labels cannot validate real device physics; use held-out regimes, uncertainty, physical baselines and experimental calibration. A +/-5 V software clip is not a hardware safety limit.

## Editorial verification — 2026-12-02
- The three principal homepage references resolve to relevant published literature: [Nature Physics (2011)](https://doi.org/10.1038/nphys2102), [Science Advances (2017)](https://doi.org/10.1126/sciadv.1602429), [Nature Communications (2025)](https://doi.org/10.1038/s41467-025-61026-3). These validate related physical phenomena, not this integrated design.
- Archived CQ-H01 and CQ-TB01 agree to the displayed precision for the unscreened gap at U=0.2 eV (162.8 meV). CQ-H01 gives 89.6 meV with nominal screening; changing assumed epsilon from 1 to 4 yields 50.8–109.5 meV. This sensitivity is conditional, not an experimental confidence interval.
- Nominal arithmetic checked: 4 × 10 + 5 × 0.34 = 41.70 nm; 3/10 = 0.3 V/nm; expected cost per good device = lot cost/(10 × yield). No new experimental evidence or simulation rerun is claimed.

## Proposed validation sequence / Secuencia propuesta
1. Freeze and label distinct architectures; version dimensions and schematics.
2. Electrostatic finite-geometry model with grounded lower electrode, dielectric interfaces, charge offsets and uncertainty; test whether fields reach NV.
3. ABC-only transport and Raman controls; NV-only baseline with charge-state stability and ODMR, Ramsey and Hahn-echo sequences.
4. Matched controls with hBN, graphene and complete stack; measure leakage, fluorescence, noise and coherence across several devices. Predefine acceptance and falsification criteria; report null results and uncertainties.
5. Compare classical optimisation baselines with the PyTorch surrogate under identical budgets. No live chip loop until hardware exists; no unattended voltage control without independent interlocks.

## Verified related literature (not exhaustive prior-art search)
- Electrically tunable band gap in trilayer graphene, Nature Physics (2011): https://doi.org/10.1038/nphys2102
- Stacking-order dependent transport properties of trilayer graphene (2011): https://doi.org/10.1103/PhysRevB.84.161408
- Direct observation of a gate tunable band gap in electrical transport in ABC-trilayer graphene (2015): https://doi.org/10.1021/acs.nanolett.5b00772
- Imaging Graphene Field-Effect Transistors on Diamond Using Nitrogen-Vacancy Microscopy (2019): https://doi.org/10.1103/PhysRevApplied.12.024018
- Solution to Electric Field Screening in Diamond Quantum Electrometers (2020): https://doi.org/10.1103/PhysRevApplied.14.014085
- Diamond surface engineering for molecular sensing with nitrogen–vacancy centers (2022): https://doi.org/10.1039/D2TC01258H

## Publication policy / Política de publicación
The author has chosen public, no-cost scientific dissemination rather than pursuing patent filing at present. This note does not establish priority of invention, patentability or freedom to operate. A dated public release may constitute prior art subject to jurisdiction and actual disclosure. Preserve originals and versioned corrections; distinguish author-supplied estimates from literature and measured data. Editorial update (2026-12-02): the author reports Zenodo v1.1, DOI [10.5281/zenodo.24736372](https://doi.org/10.5281/zenodo.24736372), CC BY 4.0. Independent resolution and file inventory verification remain pending. Licence selection for software, hardware and manuscripts must be documented separately; no third-party rights are presumed.

## Numerical replication and synthetic data audit — 2026-12-02
[CQ-REPRO-01 results](results/cq-repro-01.json) · [Standalone verification script](reproduce_models.py). Local execution with NumPy 2.3.5 and SciPy 1.17.0 reproduced 7 band gap values and 3 nominal Hartree gaps (zero difference at recorded precision), and checked the analytic ideal strip field against adaptive quadrature for 45 cases (maximum relative error 7.9e-15). This replicates the same assumptions; it is not independent experimental evidence.

The 2,000-row synthetic dataset contains 365 rows at 300 K (18.25%) and zero positive superconductivity labels. No row jointly matches 88.3 meV, 14 nA and 168.2 microseconds when rounded to one decimal; individual rounded matches are not evidence of a common operating point. Historical surrogate outputs may originate from inference rather than dataset rows, but model weights, seed and inference provenance remain to be demonstrated. Do not infer room-temperature superconductivity, device viability or calibrated performance. The original configuration mixes distinct temperature regimes and must not be read as proof that the full stack operates at 300 K. A temperature-held-out surrogate benchmark and measurement calibration remain pending.

## CQ-ES03 — robust design screening (2026-12-02)
[Source](robust_gate.py) · [Results](results/cq-es03.json). Executed with PyTorch 2.10.0 CPU and SciPy linear programming. Five nominal dielectric pairs, 81 scenarios each (±5% thickness, ±10 mV error); minimise the maximum of absolute mean-field deviation and inter-gate imbalance relative to a target of 0.15 V/nm. Nominal magnitudes capped at 2.99 V to allow the assumed voltage error. All five improved relative to the capped nominal baseline (4.70–7.79%); largest discrepancy versus LP objective 1.97e-8 V/nm. The 20/20 nm candidate has lowest objective among these five, but thicker dielectric may change capacitance and NV coupling: do not replace the V3 reference stack on this basis. This is a robust numerical search, not a neural network training run, not a hardware voltage prescription or a physical validation. Next gate: finite geometry screening, uncertainty of permittivity and independent transport/NV observables.
