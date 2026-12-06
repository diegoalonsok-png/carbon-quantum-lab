# C7 — Material Possibilities for a Solid-State Quantum Engine
**Research concept register | MODEL / HYPOTHESES ONLY | TRL 2**

This folder collects candidate material families and crystallographic-defect hypotheses for a room-temperature (300 K) solid-state quantum processor and a separately optimized vector sensor. It is a research proposal, not a claim that a new material exists or that any device has been fabricated or measured.

## Central design principle
Design the local quantum defect geometry first, then identify or engineer a host crystal that can realize it. The functional unit is defined by defect species and charge state; crystallographic site, orientation and point-group symmetry; neighboring nuclear-spin sites and isotope identities; full anisotropic electron–nuclear hyperfine tensors; dipolar couplings; strain, electric fields, phonons, surfaces and charge stability; and optical transitions/readout interface.

A target angle is not a material specification by itself. The tetrahedral bond angle 109.471° describes ideal sp3 coordination. The magic angle 54.7356° satisfies 3 cos²(theta)-1=0 and cancels a particular rank-2 dipolar term under its ideal assumptions; it does not automatically optimize a defect bond, hyperfine interaction, optical selection rule, or gate. Sweep geometry and calculate complete tensors.

## Candidate families
1. **CVD diamond / NV** — reference platform for electron spin plus 13C/15N memories; mature fabrication and isotope engineering. Questions: defect placement, charge stability, surface noise, nuclear-site selection and room-temperature control.
2. **Group-IV vacancy centers in diamond (SiV, GeV, SnV)** — optically active defects with distinct orbital/phonon behavior and symmetry. GeV is a candidate for optical interface and nuclear registers, but cryogenic results must not be extrapolated to 300 K without evidence.
3. **4H-SiC / PL6 and related defects** — essential room-temperature comparator, including experimentally demonstrated nuclear registers. Map specific defect orientation, isotope neighbors and measured hyperfine tensors.
4. **Crystalline Ge and Ge-based defects** — investigate electron/hole spin candidates, spin-orbit coupling, nuclear environment and charge/optical stability. Do not assume bulk Ge itself is a suitable single-defect qubit.
5. **GeS2 and other Ge chalcogenides** — exploratory defect-spin hosts. Require evidence for reproducible defect identity, optical addressability, spin coherence and stability at 300 K.
6. **Carbon aerogel → nanodiamond / diamond-like carbon** — exploratory precursor route. High-pressure/high-temperature conversion has literature precedent for nanodiamond-containing porous materials; grain boundaries, defects and spin noise may make it unsuitable for high-coherence registers. Not equivalent to single-crystal CVD diamond.
7. **Silica aerogel / AEROSIL (fumed silica)** — distinguish porous silica monolith from commercial fumed-silica powder. Neither is a diamond precursor by itself: SiO2 contains no carbon network to convert directly into diamond. Investigate only as photonic/mechanical scaffold or composite host, with surface paramagnets, OH groups, moisture, scattering and charge noise treated as risks.

## C7-ANGLE: defect geometry hypothesis
Investigate tetrahedral (sp3-like, ideal angle 109.471°); trigonal/axial (including group-IV vacancy symmetries); and deliberately symmetry-broken geometries with controlled local strain or substitution. For each candidate, sweep defect orientation, nuclear-site vectors, bond lengths, strain tensor and external-field orientation. Track symmetry and state labels continuously; do not label dressed eigenstates from a single-point product-basis overlap.

## Initial design objectives (targets, not measured properties)
- Operating temperature: 300 K for local processor and sensor.
- One addressable electron spin plus 2–4 nuclear memories.
- Useful hyperfine couplings: explore 10–80 MHz, then retain only values supported by calculated/experimental tensors.
- Resolved transitions: target >=10 MHz where compatible with actual spectrum and pulse bandwidth.
- Electron coherence under a specified dynamical-decoupling protocol: explore >=1 ms as aspiration, not assumed material property.
- Nuclear memory coherence: explore >=1 s as aspiration, not assumed material property.
- Gate and transfer errors: optimize without imposing a desired answer; report negative results.
- Photonic interconnect: separate subsystem; do not assume indistinguishable photons at 300 K.

## Optimization workflow
1. Enumerate host structures, defect complexes, charge states and isotope configurations.
2. Relax structures and calculate formation energies / competing charge states using validated DFT.
3. Calculate electronic levels, spin density, zero-field splitting, g tensor, hyperfine tensors and electric-field response.
4. Calculate phonons, spin-phonon coupling, thermal stability and charge conversion pathways.
5. Construct full multispin Hamiltonians and dressed spectra.
6. Optimize finite-duration MW/RF controls, leakage and robust gates.
7. Add measured/credible T1, T2, spectral diffusion, charge noise and optical readout models.
8. Independently validate with a separate numerical implementation.
9. Evaluate synthesis tolerances, isotope placement, yield, surface treatment and integration.
10. Rank by Pareto fronts (coherence, addressability, optical interface, stability, manufacturability, cost); never collapse uncertainty into one unsupported score.

## Provenance labels
Every numerical value must be tagged as PUBLISHED_MEASURED (direct experiment with exact citation and conditions), PUBLISHED_CALCULATED (published theory), INPUT_ASSUMPTION (model input and rationale), SIMULATED_C7 (named reproducible script/version), or UNKNOWN. Do not mix temperature regimes, defect species, charge states, isotope configurations or pulse protocols.

## Separate deliverables
- Processor: electron control + nuclear memory + initialization/readout.
- Vector sensor: full-rank geometry, sensitivity and field-of-view optimization.
- Photonic network: cavity, ZPL fraction, indistinguishability, collection and detector budget; cryogenic requirements separate.

## Status and preservation
MODEL ONLY; TRL 2; zero C7 devices fabricated or measured. Research-only branch and speculative folder. Do not alter Zenodo, DOI, historical releases, B.9, errata, gated records or existing public claims. No paid services or paid compute assumed. Public Pages deployment is not implied by a commit on this research branch.

## Immediate next work
Create a reproducible C7-ANGLE candidate generator and candidate registry with structure files, crystallographic site labels, tensors, uncertainty ranges, scripts, seeds, JSON outputs and independent validation logs. Start with diamond NV/GeV and 4H-SiC PL6 as experimental anchors; then expand to hypothetical Ge-based and aerogel-derived structures.
