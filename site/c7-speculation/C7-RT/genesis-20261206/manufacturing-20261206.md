# Proposed fabrication of the GENESIS crystal

Carbon Quantum Lab · 6 December 2026 · Manufacturing research protocol

## Scope and material specification

GENESIS proposes an isotopically enriched, homoepitaxial single-crystal diamond host (sp³ carbon), with NV⁻ electron-spin ancillas and intrinsic ¹⁵N nuclear data spins. A (111) growth surface and preferential [111] defect axes are the starting specification. The room-temperature operating objective is 300 K; growth and annealing are high-temperature industrial laboratory processes. The target of 99.999% ¹²C refers to an aspirational solid composition to be measured, not guaranteed by a methane supplier's certificate. Literature reports 99.999% ¹²CH₄ feedstock and preferentially aligned ensembles [1,3]; neither proves atomic registration or the same solid isotope fraction. Selected ¹³C nuclei are optional additional resources; uniformly reducing ¹³C and deliberately adding it locally are distinct design choices. Initially use intrinsic ¹⁵N rather than assume deterministic ¹³C placement.

## 1. Substrate and homoepitaxial growth

Select an electronic-grade type-IIa single-crystal (111) substrate; document miscut, polished surface, defects and initial impurity content. Prepare the surface and grow an isotopically enriched buffer and active layer by microwave-plasma chemical vapour deposition (MPCVD), using hydrogen and enriched methane. Reactor-dependent temperature, pressure, power, gas chemistry and growth rate must be calibrated on witness samples; no validated GENESIS process window is available. A high-quality (111) growth direction supports preferred NV axes [1,3], not deterministic lateral placement. Measure actual solid isotope composition by calibrated SIMS on witness material; use Raman spectroscopy, X-ray diffraction and appropriate microscopy to assess stress, crystallinity and surface morphology.

## 2. Defect creation: competing fabrication routes

Route A (preferred baseline for orientation and coherence): incorporate ¹⁵N during growth in thin delta-doped layers, then create vacancies by controlled irradiation and anneal to promote nitrogen-vacancy formation. Delta doping controls depth at nanometre scale [2], not an arbitrary atomic three-dimensional pattern. Route B: masked or focused ¹⁵N implantation into enriched diamond, followed by vacancy engineering and annealing; screen energy, dose, channeling and collision damage with a calibrated implantation model. An implanted nitrogen ion is not necessarily an NV⁻, and its final orientation need not match CVD alignment. Route C: laser-induced vacancy writing with fluorescence feedback in nitrogen-bearing diamond. Near-unity single-centre yield and 33 nm lateral accuracy were reported on a micrometre-pitch array [5]; earlier work reported approximately 200 nm transverse placement and up to 45% success [4]. Neither result establishes the 4 nm GENESIS spacing. Molecular implantation is an exploratory variant for correlated small clusters; establish actual pair statistics before adopting it. Compare routes on jointly qualified site yield, coupling, charge and coherence, not only on created defect counts.

## 3. Annealing, surface and charge engineering

Use a controlled vacuum or other appropriate qualified annealing environment to permit vacancy migration and reduce damage. The time-temperature history is a process-development variable; competing defect aggregation, loss of preferential orientation, surface graphitisation and contamination must be assessed. High-temperature annealing can improve implanted-spin coherence in specific samples [6]; the (111) ensemble study also reports a trade-off with alignment [3]. Surface termination and electrostatic environment must be engineered to stabilise NV⁻ while avoiding excessive paramagnetic donor density and surface noise [7]. Characterise after processing, not just before it. Laboratory safety and specialist equipment qualification are required; this is not a turnkey reactor recipe.

## 4. From model coordinates to measured registers

D9.4a defines a four-centre candidate with minimum nominal separation 4.011884 nm; D9.4c scales it to 16 or 25 modules. In the [111] coordinate system the model uses lattice parameter 0.3567 nm. These are ideal lattice sites, not mask dimensions. The 25 pm relative Cartesian uncertainty in earlier simulations is a sensitivity assumption, much smaller than a nearest-neighbour carbon bond (about 154.5 pm); actual fabrication errors include discrete site changes, missing/extra defects, wrong orientation, damage and charge changes. Map each fabricated cluster by optical detection, ODMR and calibrated magnetic/hyperfine spectroscopy; infer the coupling tensor and geometry with uncertainty. A diffraction-limited image cannot resolve these centres individually. Require demonstrated spectral or other selective addressability; reject unresolved sites. Feed the measured graph and uncertainties to the compiler, allow spare sites and remapping, and re-evaluate every physical gate. Do not force an ideal 100-site mask on a process without measured yield.

## 5. Fabrication-aware computational programme

F1: density-functional theory (DFT) on converged charged-defect supercells, with finite-size corrections, relaxation, charge-transition levels, hyperfine tensors and strain response. F2: SRIM/TRIM or validated binary-collision model for range, straggle and initial damage; crystal channeling requires an appropriate crystalline model. F3: molecular dynamics for cascade damage and kinetic Monte Carlo for vacancy migration, recombination and clustering, using justified barriers and comparing with measured annealing series. F4: sample the measured joint distribution of defect locations, occupancy, axes, charge and noise; generate full spin Hamiltonians and calibrated addressability maps. F5: optimise geometry and control using Python/PyTorch, independent validation samples, leakage-aware channels and circuit-level error correction. These are specified work packages, not simulations already executed. The independent-site yield illustration below is a mathematical sensitivity check only.

## 6. Qualification and scale-up

First qualify material coupons and single NV centres; then pairs at measured separations, four-centre registers, eight-centre interconnected modules, and progressively larger arrays. Measure isotope fraction, impurity content, defect population and charge stability, orientation, ODMR/hyperfine spectra, all relevant coupling tensors, T₁, Ramsey T₂*, Hahn-echo T₂, nuclear retention during optical reset, selective control, initialization and readout at 300 K. Require independently calibrated noise channels and uncertainty bounds. Existing provisional local target is Favg ≥ 0.999 and duration ≤ 1 μs; complete leakage, reset, measurement, crosstalk, cycle and logical error budgets must be separately specified. Passing material inspection does not qualify a gate, and passing a gate does not qualify GENESIS-100. The complete command-to-result chain and repeated noisy syndrome extraction must pass the integrated validation protocol. No C7 crystal has been fabricated or qualified.

## Illustrative yield sensitivity

If p is the assumed probability that an individual target site satisfies every requirement, and sites are independent and identically distributed, P(all N) = pᴺ. For 90% probability of a completely accepted array, p must be 99.8355% for 64 sites and 99.8947% for 100. Correlations, extra defects and remapping are excluded; the calculation is not a measured process yield. This motivates redundancy and graph-aware selection.

| p | P(all 64) | P(all 100) |
|---:|---:|---:|
|0.8|6.2771017e-7|2.0370360e-10|
|0.9|0.0011790185|0.000026561399|
|0.95|0.037524139|0.0059205292|
|0.99|0.52559649|0.36603234|
|0.999|0.93797496|0.90479215|

Reproduce: `node source/F0/run.mjs`.

## References

1. Michl et al. (2014), Perfect alignment and preferential orientation of nitrogen-vacancy centers during chemical vapor deposition diamond growth on (111) surfaces, Applied Physics Letters 104, 102407. https://doi.org/10.1063/1.4868128
2. Ohno et al. (2012), Engineering shallow spins in diamond with nitrogen delta-doping, Applied Physics Letters 101, 082413. https://doi.org/10.1063/1.4748280
3. Engineering preferentially-aligned nitrogen-vacancy centre ensembles in CVD grown diamond (2019), Scientific Reports. https://doi.org/10.1038/s41598-019-42314-7
4. Chen et al. (2017), Laser writing of coherent colour centres in diamond, Nature Photonics. https://doi.org/10.1038/nphoton.2016.234
5. Chen et al. (2019), Laser writing of individual nitrogen-vacancy defects in diamond with near-unity yield, Optica 6, 662–667. https://doi.org/10.1364/OPTICA.6.000662
6. Yamamoto et al. (2013), Extending spin coherence times of diamond qubits by high-temperature annealing, Physical Review B 88, 075206. https://doi.org/10.1103/PhysRevB.88.075206
7. Barry et al. (2020), Sensitivity optimization for NV-diamond magnetometry, Reviews of Modern Physics 92, 015004. https://doi.org/10.1103/RevModPhys.92.015004
8. Placement of Nitrogen-Vacancy-Centers in Diamond Through Chemical Vapor Deposition Growth Techniques (2025), physica status solidi (a). https://doi.org/10.1002/pssa.202500730
