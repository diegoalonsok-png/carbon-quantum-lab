# CNL-R01 — prospective nuclear mass benchmark

2026-12-11 | Diego A. Kurilo | Draft protocol; not a completed benchmark or formal preregistration.

Preserve v1.9, v2.0, existing engines and negative results. The existing simplified liquid-drop benchmark does not establish an independent electronic contribution.

## Data and evaluation

- AME2016 for calibration, AME2020 for development; a later independently sourced evaluation for final temporal holdout, subject to verification of availability and model training dates.
- Exclude extrapolated masses from primary evaluation; distinguish evaluated from directly measured. Record SHA-256, release, parser, units and selection rules.
- Compare published WS4, FRDM(2012), HFB-27 and Duflo-Zuker predictions only on common supported nuclides, with model provenance and training overlap disclosed.
- Compute atomic mass excess differences consistently; Sn = ME(Z,N-1) + ME(neutron) - ME(Z,N); S2n analogous; Qalpha = ME(parent)-ME(daughter)-ME(He4). Report energies in MeV; account for mass covariance where available, otherwise explicitly label independent-error approximation.
- Block by nuclide region, avoid neighboring-isotope leakage. Report pooled RMS, mean bias, coverage of 68% and 95% intervals, and subgroup results. Compare equal-complexity controls and EBMA if independently reproducible.
- Proposed decision rule: held-out Sn RMS improvement >=0.05 MeV over WS4 with improved calibrated coverage and no Qalpha RMS deterioration >0.05 MeV. Quantify uncertainty via block resampling; thresholds are study choices, not universal standards.
- No claim of novelty or causal electronic coupling from residual correlations alone.

## Current execution status

The OpenMC AME2020 mirror (blob ce12b2c4a574ecbe64344d03d7e5183f8dcab143) was parsed in JavaScript: see [coverage report](input-coverage-20261211.json). [Python reproducer](mass_pair_audit.py) is provided but not independently executed on the full source in this session. Model tables and full temporal validation remain pending.

## References

- AME2020: https://doi.org/10.1088/1674-1137/abddb0 and https://doi.org/10.1088/1674-1137/abddaf
- WS4: https://doi.org/10.1016/j.physletb.2014.05.049
- FRDM: https://doi.org/10.1016/j.adt.2015.10.002
- HFB-27: https://doi.org/10.1103/PhysRevC.88.061302
- Duflo-Zuker: https://doi.org/10.1103/PhysRevC.52.R23

References are inherited from the external AI review and require bibliographic verification before submission.


Update 11 December 2026: the Python reproducers were executed on the full source and agree exactly with the JavaScript outputs; external validation against the evaluated AME2020 tables is reported in technical note CNL-R02 (`technical-note-R02/`). Model-table comparison and temporal validation remain pending.
