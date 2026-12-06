# C7-RT SPIN12 v0.1 — MODEL ONLY

TRL 2. No C7 device fabricated or measured. This is the first explicit 12-level dressed-spin baseline for a single NV electron (S=1), one 15N nucleus (I=1/2), and one 13C nucleus (I=1/2), at a nominal 300 K operating target.

## Reproduce
```bash
python -m pip install numpy scipy pytest
python c7_rt_spin12.py
python -m pytest -q
python validate_independent.py
```

## Provenance classes
- Literature/standard baseline: NV zero-field splitting 2870 MHz; electron gyromagnetic ratio 28.024 MHz/mT; nuclear gyromagnetic ratios as encoded; 15N hyperfine tensor baseline diag(3.65, 3.65, 3.03) MHz, to be checked against the selected NV charge state/site and cited measurement.
- Assumptions: B=(0,0,2) mT, zero strain E, and no thermal bath in this first spectrum calculation.
- Missing/site-specific: the 13C hyperfine tensor. It is deliberately null by default; this means the selected 13C site has not yet been specified, not that a real nearby 13C is uncoupled.
- Simulated: 12 eigenenergies, MW/RF transition frequencies and matrix-element strengths, Hermiticity and eigensystem residuals.
- Not simulated yet: Lindblad T1/T2 at 300 K, finite calibrated MW/RF pulses, charge conversion, optical initialization/readout, SPAM, leakage to other defects, fabrication yield, or gate fidelity.

## Important architectural caveat
The 12-dimensional tensor product is a valid Hilbert-space size, but a useful 13C memory requires selecting a crystallographic lattice site and importing its anisotropic hyperfine tensor. The 15N and 13C memories are not interchangeable and their addressability must be checked from the dressed spectrum.

## Experimental comparison branch
4H-SiC/PL6 remains a parallel comparator. Room-temperature PL6 work reports nuclear-spin coherent control and storage, with reported nuclear coherence 151.0 ± 6.9 us and gate/tomography results of 97% (single-qubit) and 89% (two-qubit tomography) in a 2026 Nature Communications study. A separate 2026 PRL report describes a PL6 register with two 29Si memories, nuclear Bell-state fidelity 94 ± 2%, GHZ fidelity 89 ± 4%, and transfer fidelity 92.5 ± 2.5%. These are external experimental results, not C7 results.

## Preservation
Research branch only. Do not alter Zenodo, DOI, historical releases, B.9, errata, or gated records. Public site projection is not part of this code-only commit.
