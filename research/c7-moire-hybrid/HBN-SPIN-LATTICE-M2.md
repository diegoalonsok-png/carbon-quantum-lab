# GENESIS hBN–MOIRÉ M2 (2026-12-07)
Speculative architecture, TRL 2. Separate from all-diamond GENESIS R14. No manufactured device or experimental results from Carbon Lab.

## Evidence and hypothesis
Carbon-related hBN S=1/2 defects support room-temperature coherent control and optical readout (https://doi.org/10.1038/s41467-024-51129-8). Local electron–13C entanglement, 38 us electron coherence under dynamical decoupling, reported 2026-12-04 (https://doi.org/10.1038/s41563-026-02805-1); preprint Bell fidelity up to 0.89 (https://arxiv.org/abs/2509.23170). Purdue reports ~148 ns before decoupling. Twisted hBN interfaces exhibit electrostatic moire potential (https://doi.org/10.1038/s41563-023-01637-7) and modulation of color centers (https://doi.org/10.1038/s41563-022-01303-4), not a periodic carbon spin qubit array. Nuclear T2=162 us for a typical 13C (https://doi.org/10.1038/s41586-025-09258-7).
Propose clean hBN / carbon-defect hBN / clean hBN, orientations +theta/0/-theta. First compare untwisted and twisted bilayer controls; trilayer potentials need not add constructively. Moire can tune defect charge and optical environment; does not automatically create or reposition carbon defects or spin splitting. Actual atomic identity, placement and occupancy must be measured.

## Executed screening
Ideal two S=1/2 nodes separated by nominal adjacent-layer moire pitch r=0.2504/(2*sin(theta/2)) nm. Ising model H/h=J ZZ/4, J=51920*(10/r)^3 Hz, angular factor set to unity; assume off-resonant flip-flops suppressed, no other spins. t_CZ=1/(2J), local phases instantaneous. Start |++>, independent Markov dephasing with effective gate T2, graph state fidelity F=((1+exp(-t/T2))/2)^2. No gate control/readout/leakage errors, no hyperfine or moire Hamiltonian, no microscopic claim.
| theta deg | r nm | J kHz | t us | F T2=38us | F T2=0.148us |
|---|---:|---:|---:|---:|---:|
|1|14.347|17.581|28.440|0.54252|0.25|
|1.5|9.565|59.334|8.427|0.81100|0.25|
|2|7.174|140.633|3.555|0.91268|0.25|
|3|4.783|474.546|1.054|0.97284|0.25040|
99% modeled F at 38us requires r<=3.413nm or J>=1.306MHz; 99.9% requires r<=1.581nm. Not an optimum or guarantee. Pulse sequences retaining ZZ while suppressing noise must be experimentally verified.

## Falsifiable gates
1. Compare single carbon defects in matched bare/untwisted/twisted hBN at 300 K: ODMR, Rabi, Ramsey, echo, T1, charge stability and photon statistics; map moire registry versus emission/spin properties.
2. Demonstrate repeatable placement/activation and distinct addressable resonances, not merely dense emitters.
3. Resolve coupling between two separate defects; characterize orientation, crosstalk, gate-compatible coherence; Bell/graph fidelity lower confidence bound >0.5, engineering target >=0.9.
4. Add 13C memory and measure process survival under repeated electronic reset.
5. Four-node plaquette; characterize unwanted interactions and readout. No scale-up claim before passing.
