# CQL — evidence-led device feasibility baseline (2026-12-01)
Private research record. Not a fabrication release or patentability opinion.

## First demonstrator: room-temperature hybrid quantum current sensor
Decision: use an NV-diamond sensor as the quantum element and graphene as the electrically contacted current channel. This is a testable intermediate milestone, not a claim of a universal quantum processor. Preserve the original ABC / dual-gate architecture as a later integration hypothesis. Published precedents:
- Tetienne et al., Science Advances 2017, doi:10.1126/sciadv.1602429: integrated graphene devices directly on near-surface NV diamond, room-temperature magnetic imaging. Establishes a control architecture, not novelty.
- doi:10.1103/PhysRevApplied.17.054008 (2022): room-temperature bilayer graphene current imaging with scanning NV; sensitivities reported for that apparatus, not transferable as guaranteed values.
- doi:10.1038/s41467-025-61026-3 (2025): oxygen-terminated diamond with direct graphene contact; hBN cap can protect interface, whereas an interposed hBN barrier prevents the demonstrated charge transfer. Control groups must preserve this distinction.
- doi:10.1093/nsr/nwaf076 (2025): graphene/diamond coherence enhancement; no proof for the proposed ABC dual-gate stack.
- doi:10.1038/nphys2102 (2011); doi:10.1021/nl303375a (2013); doi:10.1021/acs.nanolett.5b00772 (2015): electrically tunable ABC gap, infrared vs transport measurements are different observables. Do not use 120 meV as a target for a specific gate voltage without matching field convention and geometry.
- doi:10.1038/s41467-024-54200-6 (2024); doi:10.1038/s41586-021-03938-w (2021): Raman identification, encapsulation, dual-gate control and contacting of ABC samples; correlated phases investigated at low temperatures.
- doi:10.1088/2053-1591/ac4fe1 (2022): hBN out-of-plane permittivity 3.4 +/- 0.2. Breakdown/leakage must be measured for actual flakes.
- doi:10.1038/s41586-021-03926-0 (2021): rhombohedral trilayer superconductivity, not evidence of room-temperature superconductivity.
- doi:10.1038/s41467-021-24494-x (2021): optical/electrical readout of individual NV nuclear spins at room temperature; does not demonstrate our proposed electronic coupling.
- doi:10.1080/14686996.2026.2691682 (2026): review of optical and electrical magnetic resonance readout approaches.

## Staged controls and acceptance criteria (proposed, not measured)
M0: bare oxygen-terminated NV diamond. Measure optical contrast, ODMR resonance, T1, T2*, Hahn echo T2, temperature and magnetic-field drift; record actual NV depth and orientation.
M1: matched graphene direct-contact region vs bare control and interposed-hBN control. Same NVs before/after where possible, identical microwave/optical settings, randomized measurement order. Quantify paired effects with confidence intervals and report failed devices, not just best NV.
M2: separately fabricated ABC dual-gate electronic test structure. Raman map before/after transfer; AFM hBN thickness; measure leakage and contact resistance, charge neutrality offset, gate capacitance, transport versus temperature, and gap by appropriate method. Independently validate against published data. No assumption of room-temperature correlated phases.
M3: integrate only after M1 and M2 pass; compare lateral adjacency (retains accessible interface) against vertical stack (risk of screening, distance, extra charge noise). Do not assume direct-contact coherence persists with biased graphite/graphene electrodes.
M4: demonstrate measurable, reversible correlation of graphene current with NV signal; current reversal, current-off and dummy-channel controls; separate thermal shifts from magnetic shifts and project field onto measured NV axes. Proposed acceptance criterion SNR >=5 under fixed declared measurement bandwidth and averaging time, reproducible across >=3 independent devices, with uncertainty. Thresholds are internal targets, not literature results.
M5: only if quantum logic is pursued, require defined qubit encoding, initialization, coherent control, calibrated readout, coupling and gate/process fidelity; an energy gap or magnetometry signal alone cannot certify a processor.

## Numerical benchmark CQ-NV01
Uniform current strip analytic Biot-Savart integral vs 20,000-segment numerical quadrature for 45 cases. Field magnitude and maximum possible axial Zeeman shift; no predicted SNR or T2. Must later include return path, finite channel, vector field, realistic NV orientation, Joule heating and measured noise. Gate voltages do not determine current without transport characterization.

## Publication and IP
Research stays private. Search prior art before claiming novelty; the general graphene/NV integration is already demonstrated. No clinical, manufacturing or commercial readiness claim. Experimental work and costs require a laboratory and user approval. Sources checked online; some only abstracts/excerpts accessible. No exhaustive review claimed.
