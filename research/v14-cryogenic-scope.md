# CQL — v1.4 cryogenic scope decision (2 December 2026)
Status: design decision, computational research; no integrated prototype. Original Zenodo v1.1 DOI 10.5281/zenodo.24736372 unchanged.

## Current programme
The full ABC/hBN/NV stack is a proposed cryogenic hybrid quantum sensor, with nominal target 0.3 K; operation at ambient temperature is not demonstrated and is no longer a performance claim or baseline target. A classical PC is an external host, not a demonstrated quantum accelerator. Simpler ambient-temperature NV/graphene controls remain legitimate separate research candidates.

## Author-supplied v1.4 results (not independently reproduced)
| T (K) | Hahn T2 (us) | CPMG 8 T2 (us) |
|---:|---:|---:|
|0.3|185|638|
|10|151|423|
|20|116|268|
|50|10.5|15.3|
|77|1.4|1.9|
|300|0.0016|0.0022|

Other reported numbers: AC sensitivity 4.9 nT/sqrt(Hz) at 0.3 K, 185 at 77 K and 130000 at 300 K; correlated Monte Carlo pass fraction 79.2%, gap 88.1 +/- 4.6 meV; XY8 704 us vs CPMG 632 us in a separate comparison; central aggregate MW interference 75% vs nearest-neighbour 6.8%. Source: author-supplied summary in chat, not raw CSV or source code. The two CPMG numbers require reconciliation. No experimental evidence or independent rerun. Do not use these figures as specifications or manufacture yield.

## Scientific qualifications
- A pessimistic thermal model is not proof of physical impossibility. Need explicit temperature-dependent noise spectrum, T1/T2 measurements or calibrated parameters and finite pulse checks (nanosecond T2 can invalidate assumed pulse protocol).
- ABC electric-field-induced band gap is distinct from low-temperature correlated phases; the minimal Hartree model CQ-H01 does not establish a correlated-phase transition or a gate-voltage calibration. See doi:10.1038/nphys2102 and doi:10.1021/acs.nanolett.5b00772.
- NV room-temperature magnetometry exists, including direct-contact diamond/graphene interface research: doi:10.1038/s41467-025-61026-3 and doi:10.1093/nsr/nwaf076. Those results do not transfer to the complete gated stack.
- Aggregate 75% requires definition (amplitude, power or probability), coherent phase treatment and pulse protocol; do not interpret a sum of pairwise percentages as a gate-error probability. A 1D 8 MHz/um gradient at 2 um pitch gives five nominal frequency groups for 25 sites. Larger spacing (4–5 um) is a candidate, not a demonstrated fix; a 5x5 grid would span 16–20 um, exceeding the existing 12x12 um candidate channel before margins.
- Cryogenic heat load, cooling power at 0.3 K, wiring, optical absorption and microwave duty cycle must be modelled before system cost or feasibility claims.
- Preserve historical manuscripts as historical. The current scope supersedes earlier ambient-operation ambitions; no original deposit modified.
