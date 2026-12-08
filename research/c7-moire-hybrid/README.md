# C7–MOIRÉ HYBRID M0
**MODEL ONLY · TRL 2 · SPECULATIVE RESEARCH**. No fabricated or measured C7 device. Independent exploratory branch; preserve all-diamond GENESIS R14 and ABC trilayer track.

## Findings (external literature and local screening, not a device)
- Alternating twist absolute angles (+theta,0,+theta); helical (+theta,0,-theta). At theta=1.5 degrees, nominal pairwise moire period 9.397 nm and nominal density 13,077 cells/um². Cells are not qubits; reconstruction not modeled.
- Dual gate +V/-V does not imply fixed layer charges; solve electrostatics self-consistently.
- At 300 K, kBT=25.852 meV. A 100 meV separation of bands is not a spin memory gap. Boltzmann factor 0.0209 is a scale diagnostic, not an error probability.
- External monolayer graphene/diamond experiment reported T2 21.7 to 36.8 us (69.6% increase, 41.0% reduction in inverse T2); this is not a C7 or trilayer result.
- Exponential pure dephasing example Favg=(2+exp(-t/T2))/3 at t=10 us: 0.876920 before vs 0.920684 after. No gate, reset, T1, leakage or readout error included.

## Proposed controls and stop conditions
Compare bare oxygen-terminated diamond, monolayer, hBN-only, and trilayer with/without hBN. Screen NV depths 5/10/20/50 nm and spacer 0/1/3/5/10 nm, not an optimized design.
Measure T1, T2*, T2 under matched sequences, ODMR contrast, photon rate, charge stability, nuclear memory survival during optical reset, heating and DEER.
Target T2 ratio >=1.2, T1 ratio >=0.9, no worse usable readout SNR or charge stability; require uncertainty and matched controls. Stop if optical reset destroys memory. Direct moire qubit requires individually addressable two-level spin, initialization, Rabi/Ramsey, T1/T2 and readout at 300 K.
Local Python screening passed five sanity assertions; this is not microscopic simulation or R14 cycle validation.

## References
- https://doi.org/10.1126/sciadv.adi6063
- https://doi.org/10.1126/science.abg5641
- https://doi.org/10.1093/nsr/nwaf076
- https://doi.org/10.1038/s41467-025-61026-3
- https://doi.org/10.1038/s41467-021-24494-x
