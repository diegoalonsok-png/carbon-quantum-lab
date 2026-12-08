# HBN-P7 — Two-node quantum memory at 300 K (8 Dec 2026)

TRL 2; executed PyTorch 2.10 CPU, complex128. No fabricated device. Two electronic spins act as processing/optical interface; two 13C nuclei as candidate memories. A logical 0 is not an absent electron. Store arbitrary two-electron density matrix by simultaneous logical local SWAPs, reset electrons by partial trace and replacement, apply independent thermal relaxation/dephasing and reset-associated phase flips to nuclei, retrieve by reverse SWAP. The quantum information is transferred, not copied. This is a memory-channel test, not a complete physical processor simulation.

Literature: Gao et al., Nature 643, 943–949 (2025), https://doi.org/10.1038/s41586-025-09258-7 : local electron–nuclear gate, SWAP polarization transfer, nuclear Ramsey T2*=16.6 us and Hahn echo T2=162 us. Neither number proves coherence under optical reset. Gao et al., https://doi.org/10.1038/s41563-026-02805-1 : local electron–nucleus entanglement, not two remote defects.

## Executed model
Assume nuclear T1=1000 us (hypothetical), effective T2=162 us (optimistic scenario), local Pauli error probability 0.005 per memory per transfer, independent nuclear phase flip probability 0.0001 per reset, reset duration 5 us, initially perfect nuclear initialization. Time includes reset. No finite SWAP duration, physical hyperfine Hamiltonian, imperfect nuclear initialization, correlated noise, charge dynamics, electron gate errors or optical readout. Reset stress models one ideal discard/prepare plus cumulative phase flips and elapsed storage, not actual repeated optical pulses.

| Additional hold (us) | Favg channel | F basis 00 | F (+i,0) | F Bell+ | 
|---:|---:|---:|---:|---:|
|0|0.95849347|0.98187277|0.96935827|0.94845351|
|1|0.95353413|0.98090065|0.96596337|0.94235891|
|10|0.91085740|0.97221660|0.93635064|0.89055053|
|50|0.75742720|0.93499947|0.82312807|0.71481158|
|100|0.62640179|0.89147607|0.71566961|0.58040330|

Ideal recovery 1 for all 12 state probes; process entanglement fidelity 1. At hold=10 us process entanglement fidelity 0.88857175, Favg=(4Fe+1)/5=0.91085740. State 00/11 incoherent mixture and Bell+ have identical computational basis probabilities, but mixture has Bell overlap 0.5. Check X/Y correlations and full process tomography, not only populations. Normalization and positivity checked for states and Choi matrices. 

| Resets | Favg | Matched idle with zero extra reset phase flips | 
|---:|---:|---:|
|1|0.95849347|0.95864253|
|10|0.77293155|0.77391233|
|100|0.34226514|0.34256633|
|1000|0.25066705|0.25066705|

This scenario is dominated by elapsed storage time, not evidence that a real reset is harmless.

## Conditional design sensitivity
Hypothetical reset 1 us, Pauli probability 0.001 per memory per transfer, reset phase flip 0.0001, T1=1000 us. Favg and Bell fidelity:
| T2 (us) | additional hold (us) | Favg | F Bell |
|---:|---:|---:|---:|
|16.6|0|0.95040145|0.93888345|
|16.6|1|0.90810260|0.88836387|
|16.6|10|0.65434178|0.62535976|
|162|0|0.99135833|0.98921244|
|162|1|0.98611852|0.98269164|
|162|10|0.94103930|0.92726883|
|1000|0|0.99545299|0.99431895|
|1000|1|0.99426199|0.99283180|
|1000|10|0.98363617|0.97958045|

Bisection for T2=162 us and these optimistic parameters: maximum extra hold for Favg >=0.99 is ~0.25836 us, excluding SWAP duration. Bell fidelity is already below 0.99 at hold=0. A target is not demonstrated capability. Prioritize measurement of hyperfine gate fidelity, reset-dependent nuclear coherence and optical photon statistics, then integrate physical control from P6. No extrapolation to large arrays. All-diamond R14 unchanged.

Reproduce baseline: python validation/hbn_p7_memory.py. To reproduce sensitivity: import report from hbn_p7_memory; call report(hold=h,t2=t,reset_us=1,pswap=.001,preset=.0001); matched idle report(hold=0,nreset=n,preset=0). 
