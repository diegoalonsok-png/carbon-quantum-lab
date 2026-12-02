# v1.3 candidate design review — 2026-12-02
Not a release or experimental result. Canonical v1.1 deposit remains unchanged.

CQ-AUTOGRAD01: original script executed and five float64 Adam restarts checked against SciPy differential evolution. Objective 1.82290428 to 1.99906895 (+9.66%); synthetic optimum follows explicit priors. Reject this surrogate as a physical design engine; retain the method. The current, gap, coherence and yield are uncalibrated. See [record](results/cq-autograd01.json).

## Proposed changes and acceptance criteria
- CPMG and XY8: research candidates, not confirmed coherence improvements. 186*N^0.6 produces 648 us at 8 pulses and 982 us at 16; no XY8 dynamics simulated. Lack of enhancement does not identify charge noise uniquely. Require noise spectral density, filter functions, finite pulse errors and experimental calibration.
- SIL: 28% to 55% collection is an optical assumption already assessed by CQ-OPTTH01, not measured. No geometry or process approval.
- Zeeman gradient: assumed 8 MHz/um and 2 um pitch imply 16 MHz nominal frequency separation, or 2838, 2854, 2870, 2886, 2902 MHz about 2870 MHz. Equivalent axial gradient about 0.285 mT/um at 28.024 GHz/T. No demonstration of selective addressing or <2% crosstalk; five columns do not resolve all 25 sites. Require field orientation, linewidth, Rabi frequency and magnet field map.
- Guard ring: <0.3 pA is an unverified target. A grounded ring can collect lateral leakage but does not eliminate vertical dielectric leakage; assess current balance, electrostatics and perturbation of the sensing signal.
- Eg and Isd cannot be assumed invariant after architectural changes.
- Three chips, two passing, is a proposed pilot, not evidence of yield or a guarantee of peer review.
- Digital twin and synthetic AFM/Raman classifier: future software benchmarks only; do not claim calibrated instrument predictions or physical yield.
- Preserve original V3; no fabrication or new Zenodo version authorised. Public updates are research notes in the daily register, in English and Spanish.
