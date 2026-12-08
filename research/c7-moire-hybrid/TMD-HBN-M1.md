# C7–TMD/HBN M1 — comparative research, 2026-12-07
Independent exploratory track; no changes to all-diamond R14. No experimental Carbon Lab data. 

## Evidence
- MoS2/WSe2: moire-localized interlayer excitons at room temperature; not a demonstrated spin qubit or coherent spin-photon interface. https://doi.org/10.1038/s41467-024-53083-x
- MoSe2/WSe2: another study reports detrapping above 100 K; material-specific distinction. https://doi.org/10.1038/s41467-024-44739-9
- Single moire exciton optical coherence >12 ps at 4 K; not resident spin coherence. https://doi.org/10.1038/s41467-024-48623-4
- Charged WSe2 dots: optical single spin-valley initialization, not proof of room-temperature gates. https://doi.org/10.1038/s41565-019-0394-1
- hBN carbon-related defect: Gao et al., Nature Materials, published 2026-12-04, electron and 13C nuclear spin entanglement at ambient conditions, Bell tomography, electron T2=38 us under dynamical decoupling, nuclear memory. https://doi.org/10.1038/s41563-026-02805-1
- WSe2 can quench NV fluorescence via energy transfer: https://doi.org/10.1002/qute.201900088 . No assumption of coherent transfer.

## Screening actually executed with Python
Exponential dephasing-only proxy Favg=(2+exp(-t/T2))/3 with T2=38 us (not necessarily gate-time T2): Favg at 100 ns=0.9991239602; 1 us=0.9913424845; 10 us=0.9228735089. 99.9% requires t<=114.17 ns in this model. No gate/measurement/reset errors included.
Electron-electron dipolar scale J/h=mu0/(4*pi)*(2*muB)^2/(h*r^3), no angular factor: 5 nm=415.36 kHz, 10 nm=51.92 kHz, 20 nm=6.49 kHz. At 10 nm J/h*T2=1.973; not an entangling gate fidelity or a scalable architecture. Actual coupling tensor, geometry, addressing and decoupling required.

## Proposed sequence
1. Reproduce hBN single-defect optical readout and electron/nuclear control at 300 K.
2. Bell tomography, lower confidence bound F_Bell>0.5; engineering target >=0.9.
3. Test nuclear memory under 1,10,100,1000 electron optical resets using process tomography and matched idle control; no claim of demonstrated survival.
4. Test two distinct defects; distinguish a two-defect link from a local electron-nuclear pair.
5. Test TMD separately as optical interface: spectral matching, photon statistics, spin-dependent contrast, coherence, transfer process fidelity; compare bare hBN and spacer controls. No assumption of deterministic placement or efficient coherent transduction.
6. Only then investigate arrays. Prioritize hBN for memory/processing, TMD for optical interface, graphene for electrical controls. These are hypotheses, not a fabricated stack.
