# Experimental evidence atlas and laboratory acceptance protocol
**Carbon Quantum Lab · independent research · 12 December 2026**  
Supplement to the frozen academic edition c49360a3. Literature evidence, not new experimental measurements by CQL. No institutional affiliation or endorsement is implied. Publisher/abstract records consulted on 12 December 2026; complete article and raw-data reproduction remain separate review stages.

## 1. Claim-to-experiment concordance

| ID | Experimental publication and DOI | What was actually demonstrated | Limit of inference for Carbon |
|---|---|---|---|
| E01 | Wu et al. (2019), npj Quantum Information, [10.1038/s41534-019-0129-z](https://doi.org/10.1038/s41534-019-0129-z) | Ambient programmable two-qubit NV electron/14N processor, initialization, logic and readout. | Not the exact 15N GENESIS EN reset-separated implementation. |
| E02 | Neumann et al. (2010), Science, [10.1126/science.1189075](https://doi.org/10.1126/science.1189075) | Room-temperature projective single-shot nuclear measurement using a QND protocol. | QND of a selected observable is not preservation of arbitrary unknown state through power cycling. |
| E03 | Jiang et al. (2009), Science, [10.1126/science.1176496](https://doi.org/10.1126/science.1176496) | Repetitive electronic spin readout via nuclear ancillae, coherent control of up to three spins at room temperature. | Ancilla-assisted repeated readout differs from independent computation/reinitialization. |
| E04 | Shields et al. (2015), Phys. Rev. Lett., [10.1103/PhysRevLett.114.136402](https://doi.org/10.1103/PhysRevLett.114.136402) | Room-temperature photoionization maps electron spin to charge; subsequent charge discrimination, readout noise within factor 3 of spin-projection noise in nanofabricated beams. | Charge discrimination fidelity is not spin conversion fidelity. SCC uses intermediate charge. |
| E05 | D'Anjou et al. (2016), Phys. Rev. X, [10.1103/PhysRevX.6.011017](https://doi.org/10.1103/PhysRevX.6.011017) | Adaptive inference from NV charge readout, approximately twofold experimental speedup. | Not a demonstrated EN joint-bit error of 10^-4 or number of reset cycles. |
| E06 | Cambria et al. (2025), Phys. Rev. X, [10.1103/jdzq-jbfz](https://doi.org/10.1103/jdzq-jbfz) | Parallel electronic-spin control/readout of over 100 individual NVs. | Not 100 coherent qubits or 50 validated EN/NN registers. |
| E07 | Phys. Rev. Lett. (2017), [10.1103/PhysRevLett.118.150504](https://doi.org/10.1103/PhysRevLett.118.150504) | Single-shot weakly coupled 13C readout at room temperature: 330 kHz coupling, 95.5% fidelity, 200 ms. | Different nucleus, coupling and optical protocol; no assumption of microsecond joint readout. |
| E08 | Phys. Rev. Lett. (2013), [10.1103/PhysRevLett.110.060502](https://doi.org/10.1103/PhysRevLett.110.060502) | Single-shot readout of multiple nuclear spin qubits under ambient conditions. | Supports NN components, not Carbon's exact pair, pulse and reset parameters. |
| E09 | Gulka et al. (2021), Nature Communications, [10.1038/s41467-021-24494-x](https://doi.org/10.1038/s41467-021-24494-x) | Photoelectrical detection of intrinsic 14N mediated by NV electron at room temperature. | Electrical measurement is not the laser fluorescence-only path. |
| E10 | Nature Communications (2015), [10.1038/ncomms9748](https://doi.org/10.1038/ncomms9748) | Room-temperature universal gate set with average single-qubit fidelity 0.999952 and two-qubit fidelity 0.992. | Different metrics: single-qubit gate fidelity cannot be transferred to two-qubit readout or reset-separated decision error. |
| E11 | Phys. Rev. Applied (2025), [10.1103/PhysRevApplied.23.034052](https://doi.org/10.1103/PhysRevApplied.23.034052) | Experimental high-fidelity gate set for NV electron/nuclear two-qubit register. | Independent calibration and protocol differences must be reviewed before numerical comparison. |
| E12 | npj Quantum Information (2025), [10.1038/s41534-025-01164-0](https://doi.org/10.1038/s41534-025-01164-0) | Randomized benchmarking of a four-qubit ambient NV register; electron relaxation identified as a limiting mechanism in that setup. | Provides benchmark and counterevidence to extrapolating ideal gate error to zero. |
| E13 | Yamamoto et al. (2013), Phys. Rev. B, [10.1103/PhysRevB.88.201201](https://doi.org/10.1103/PhysRevB.88.201201) | Molecular 15N2+ implantation produces NV pairs with magnetic coupling up to 55 kHz. | Not deterministic placement, yield or shallow coherence for C7-1. |
| E14 | Dolde et al. (2013), Nature Physics, [10.1038/nphys2545](https://doi.org/10.1038/nphys2545) | Room-temperature entanglement between two individual NV defect spins. | Not C7-1 fabricated with the proposed route. |
| E15 | Nature Communications (2014), [10.1038/ncomms4371](https://doi.org/10.1038/ncomms4371) | Optimal-control operations and entanglement in neighboring NV register at ambient conditions. | Precedent for R41–R44 control research, not replication of its numerical engine. |
| E16 | Phys. Rev. X (2025), [10.1103/PhysRevX.15.021069](https://doi.org/10.1103/PhysRevX.15.021069) | Ambient two-NV electronic gate fidelity (96.0 ± 2.5)%. | Direct experimental comparator to C7/R43–R44; no 99.99% claim. |
| E17 | Ovartchaiyapong et al. (2014), Nature Communications, [10.1038/ncomms5429](https://doi.org/10.1038/ncomms5429) | Mechanical strain interaction with an individual diamond spin. | No validation of notch shielding, magic-angle tolerance or thermal isolation. |
| E18 | Tetienne et al. (2017), Science Advances, [10.1126/sciadv.1602429](https://doi.org/10.1126/sciadv.1602429) | NV magnetic imaging of current in monolayer graphene; projected sensitivity at microampere scale. | Neither ABC multilayer integration nor modeled nanoampere sensitivity demonstrated. |
| E19 | Lui et al. (2011), Nature Physics, [10.1038/nphys2102](https://doi.org/10.1038/nphys2102) | Electric-field tunable gap in ABC trilayer graphene, spectroscopic evidence. | Not CQL's common operating point or NV hybrid chip. |
| E20 | Stern et al. (2024), Nature Materials, [10.1038/s41563-024-01887-z](https://doi.org/10.1038/s41563-024-01887-z) | Individual hBN defect at ambient conditions: Ramsey 106(12) ns, echo 228(11) ns, ten-refocusing-pulse coherence 1.08(4) µs. | Strong empirical limit on extrapolation to long coherent interfaces; no diamond transfer. |
| E21 | Gao et al. (2025), Nature, [10.1038/s41586-025-09258-7](https://doi.org/10.1038/s41586-025-09258-7) | Detection and control of individual nuclear spins in a van der Waals material. | Does not demonstrate hBN–diamond coherent transfer. |
| E22 | Nature Materials (2022), [10.1038/s41563-022-01329-8](https://doi.org/10.1038/s41563-022-01329-8) | Optical nuclear polarization and coherent control in hBN at room temperature. | Ensemble/material-specific evidence, no integrated interface. |
| E23 | AME2020 part I (2021), Chinese Physics C, [10.1088/1674-1137/abddb0](https://doi.org/10.1088/1674-1137/abddb0) | Evaluation of experimental atomic-mass inputs and adjustment procedure. | Not independent confirmation of proposed stellar chronology. |
| E24 | AME2020 part II (2021), Chinese Physics C, [10.1088/1674-1137/abddaf](https://doi.org/10.1088/1674-1137/abddaf) | Evaluated mass tables and uncertainties. | Independent benchmark, not proof of an electron-driven nuclear asymmetry mechanism. |

## 2. GENESIS EN: preregistration proposal, not performed

Start with one characterized NV electron/nuclear module at nominal 300 K; identify isotope, orientation, magnetic field, hyperfine tensor and charge state. A 14N precedent does not substitute for calibration of the intended 15N register.

* EN-L0 — materials and spectroscopy: report ODMR, charge occupation, field, temperature, Ramsey T2*, Hahn T2, T1, optical count histograms and fit uncertainty.
* EN-L1 — initialization and control: prepare all four computational basis states plus independently chosen superposition and Bell states; calibrate controls using a gate-characterization method and quantify leakage separately from SPAM. Stop if measured coherence/control is insufficient for the proposed circuit duration.
* EN-L2 — terminal optical readout: characterize a joint 4-by-4 confusion matrix, nuclear mapping, charge conversion, spectator disturbance and inconclusive events. Compare fluorescence and SCC as distinct paths; SCC is not a charge-intermediate-free readout.
* EN-L3 — reset-separated cycles: define whether control/illumination is disabled or the full apparatus powered down. Randomize input and trial ordering, record classical output and timestamps, verify new preparation after each reset, distinguish same-observable repetitions from unknown-state reconstruction. Measure drift, correlations and reset failure. Preregister finite maximum repetitions and inconclusive handling.
* EN-L4 — held-out decision validation: freeze calibration and stopping rule before independent test trials. Record all trials including failed preparation, rejected outcomes and timeouts. Report class-specific error, acceptance, unconditional error, latency distribution and confidence intervals. Control for common-mode faults.
* EN-L5 — only after single-module acceptance, evaluate 50 independent modules with shared clock/control failure, cross-talk, joint error budget and measured throughput. No intermodule coherent link is presumed.

### Statistical acceptance illustration

For independent representative trials with a frozen protocol and zero failures, the one-sided exact 95% upper error bound is 1 - 0.05^(1/n). For target 1e-4 the minimum is 29,956 independent completed decision trials, not raw optical interrogations. For each of four basis inputs to meet the same per-class bound with simultaneous 95% confidence via Bonferroni, use alpha=0.0125 per class: 43,819 trials per class, 175,276 total with zero failures. This does not certify arbitrary input states, process fidelity, coherence or a shared failure mode. Report acceptance and unconditional outcomes; do not silently discard inconclusive trials. With observed failures use exact binomial intervals or a justified dependence-aware method.

## 3. Other programmes: independent test gates

C7-1: use existing Run 0; preserve median Hahn T2 <100 µs stop criterion and distinct CZ/Bell thresholds. Do not apply EN-L0–L5 as if they were C7-1.
C7-Ring / C7-64: measure geometry, coupling, yield and independent channels; no coherent large processor claim.
Angle-Notch: compare patterned and unpatterned controls with calibrated strain/orientation; report actual J and uncertainty.
Diamond–Graphene: compare current-on/off, NV-free or off-resonant controls, gate sweep, field reconstruction and temperature; separate projected sensitivity from measured detection.
GENESIS NN: calibrate two nuclear spins, ancilla return and readout-induced nuclear flips independently; E07–E09 provide component precedents.
hBN–Moiré: characterize the defects individually and demonstrate a coherent transfer-and-return witness with controls before using a hybrid memory in a performance forecast.
Cosmic Nucleogenesis: compare predictions to evaluated nuclear masses, reaction/decay data and astrophysical observations with uncertainties and holdout tests; preserve existing annex unchanged.

## 4. Scientific release gate

A DOI establishes a persistent citation, not validation. Own Zenodo deposits (including EN 24992785) still require direct version and file-hash concordance. All 24 records above are published-literature antecedents or evaluated-data references, not evidence of CQL building a device. Direct source verification used publisher/indexed abstract records and selected full text; complete data/figure replication remains outstanding. A target of 9.95/10 is editorial aspiration, not a measured quality score. Do not claim it achieved on citation counts. Independent review and original laboratory execution are distinct outstanding stages. No edits to site/ are authorized by this supplement; preserve the complete scientific site lock and original research.
