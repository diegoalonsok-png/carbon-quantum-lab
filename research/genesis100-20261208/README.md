# GENESIS-100 EN — current engineering reference and research archive
Carbon Quantum Lab | Diego Alonso Kurilo | 2026-12-09
MODEL ONLY — TRL 2. No hardware validation or quantum advantage.
- [Preprint 1.1](paper.md)
- [Sequential replay](sequential/README.md)
- [LATE/QSW](late-qsw/README.md)
- [AI review record](AI_REVIEW_20261209.md)

Run the original scripts in separate working directories using Python and PyTorch 2.10 CPU; preserve archived JSON before execution. EN uses one electron and one intrinsic nitrogen nuclear spin; NN R65.1/R65.2 is a separate research track. Begin with one physical node, then scale only after measured gates, readout and reset pass. No new numerical run is asserted by this archival commit.

## Current reference and continuation rules
- [Published engineering preprint V1, DOI 10.5281/zenodo.24992785](https://doi.org/10.5281/zenodo.24992785) (author screenshot, published 9 December 2026; deposited-file concordance pending).
- [Public EN research centre](../../site/genesis-en-research.html).
- Continue from EN, not NN R65.1/R65.2. Preserve all prior models, code and results as separate research records.
- Author's operating objective: optimize the first ten executions using calibrated sequential stopping; report inconclusive/recalibrate if unmet. Historical LATE cap = 50, not 10. Do not assert a universal physical ten-shot limit.
- [LATE original results](late-qsw/results.json): nominal 245 µs logical cycle, one-node mean 6.1974 shots, fifty-node local mean 7.969792 shots; maxima 20 and 27 respectively. No physical device validation. Do not overwrite these archives during future experiments.

## Current technical design report
- [Unified EN master report 1.3](GENESIS_EN_MASTER_R13.md)
- [Technical corrections](ERRATA_20261209.md)
- [Construction and critical path](CONSTRUCTION_R13.md)
- [Experimental and numerical supplement](r13/README.md)
