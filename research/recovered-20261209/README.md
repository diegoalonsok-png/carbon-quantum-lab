# Verified research recovery — 9 December 2026
This directory preserves selected exact-byte text files recovered from the author's uploads. Git blob IDs were compared with hashes computed on the original bytes. No historical file was overwritten. These are MODEL ONLY / TRL 2.

## Start here: GENESIS electron–nuclear (EN)
- Publication V1: https://doi.org/10.5281/zenodo.24992785 — open publication evidenced by author screenshot; exact deposited binary concordance not independently checked.
- [Research centre](../../site/genesis-en-research.html)
- [Original model and results](EN/original/) · [LATE engine](EN/late.py) · [original seed results](EN/results.json) · [fresh-seed replay](EN/fresh-seed/).
- R14 (26-page uploaded draft) sections 12–14: four-outcome calibrated sequential likelihood, wrong-acceptance allocation 1e-5, cap 50, QSW 30.459207 µs under assumed T2=1 ms and amplitude floor .97. Coherent gate plus first mapping ≤QSW; not the full cycle. Seed 20261209: 245 µs logical cycle; one-node mean 6.1974 shots; 50-node local mean 7.969792, job mean 13.33695; seed 20261210: 240 µs, 6.24995, 8.161543, 13.5478 respectively. Both nominal 20,000-job simulations report zero wrong and inconclusive jobs, upper 95% bound 1.49775e-4 under independent trials. Persistent inversion and optical drift fail. Author's requested operating objective: optimize the first 10 executions. No physical ten-shot cutoff is established by R14; test a prospective ten-shot cap with abstention, not forced acceptance. These simulations do not establish device fidelity or advantage.
- Do not use nuclear–nuclear rates, gate fidelity or timings as EN evidence.

## Separate nuclear–nuclear (NN) research
- Report v2: https://doi.org/10.5281/zenodo.24990329. The uploaded R65.1 manuscript and separate cycle and engineering supplements are preserved as related drafts, not asserted identical to the deposited v2.
- [R65.1 manuscript](NN/MANUSCRIPT.md) · [corrections](NN/CORRECTIONS.md) · [package checks](NN/PACKAGE_CHECKS.json) · [original checksum list](NN/SHA256SUMS.txt). The checksum list describes the original full package, not this selected subset.
- R65.1 nominal CZ average fidelity 0.999000495882; joint readout 0.999141742456 conditional on fixed q=1e-6 per interrogation; illumination-dependent q fails 0.999. Cycle follow-on and engineering supplement do not validate EN.
- [Existing NN centre](../../site/genesis-research-20261208/index.html).

## Binary provenance
Both uploaded ZIPs passed ZIP CRC testing; all 21 entries in EN audit.json's SHA-256 map and all 11 entries in NN cycle ZIP SHA256SUMS matched. The EN ZIP's paper.pdf is a distinct byte sequence from the uploaded R14 and R1.2 PDFs. The two uploaded R65.1 MANUSCRIPT PDFs are byte-identical. The original PDFs and ZIP binaries are not committed in this recovery; the hashes below identify the uploaded originals and must be checked before asserting file-level agreement with deposits. No new full replay is claimed.

| Uploaded file | SHA-256 |
|---|---|
| GENESIS_Engineering_R14(1).pdf | 2fc86cad9a8209642d22f4206286e17bbe26ef36788ca84ddde593d6fa995b56 |
| GENESIS_Construction_Mathematics(1).pdf | e1bd45ae0abb4dcc1c95ae97fa0b78a16c5e6d530ff050c98c5016bd06cb302c |
| GENESIS_Construction_Complete_Research(1).zip | 60035809f880d5ff1d60bb70955d05326086bb3c9cec5040e300eb8f8e407354 |
| MANUSCRIPT(1).pdf and MANUSCRIPT(2).pdf | fc0ec0a8d8b3729286afc26091e5e4a006f95522334cad0ff341acbddd9c2ac3 |
| GENESIS100_Technical_Atlas(1).pdf | 94b0156467f192fddd7961913ec8f632a9deaa9c6158efd15881398ae25f4f67 |
| Diamond_Nuclear_Spin_Cycle_Manuscript(1).pdf | aa99bdd0e93f89b3b6415e3213c535d2d685c220385887a0d24ed7ae36230d5a |
| Diamond_Nuclear_Spin_Cycle_Research(1).zip | 3f5acc6e4abca8fe2d7e9e477fba8a1bbc33161efd888ea6f0c306770595136b |
| Diamond_Register_Engineering_Feasibility(1).pdf | 523f9fdfe15f26a5edc2d34431a4bce0055d088c085b0fc8e15e03abfb6e92ef |

## Exact-byte recovered text
- [EN/late.py](EN/late.py) — Git blob `8c43ff6dde8ca948f3ae07dfd623f18229ca9d89`
- [EN/fresh-seed/late.py](EN/fresh-seed/late.py) — Git blob `e08229d0dbbd0e0e3ca451595fb9b1dd8d86b91b`
- [EN/fresh-seed/results.json](EN/fresh-seed/results.json) — Git blob `11d8e7d4a7c4935fa92c9cc40719b6c5f37cf297`
- [EN/results.json](EN/results.json) — Git blob `fc6cf9c1d607440bdb9880eab1da25ee1e144730`
- [EN/original/model.py](EN/original/model.py) — Git blob `0d3b56a7e133ae5c782a22c4d2227b7954e372de`
- [EN/original/results.json](EN/original/results.json) — Git blob `d948060f20cba447d3fa11e1d5be2af6a24f8666`
- [EN/original/paper.md](EN/original/paper.md) — Git blob `a94decfa764efa0dbae940cb4c055eb766315634`
- [NN/MANUSCRIPT.md](NN/MANUSCRIPT.md) — Git blob `59a47b6da607b025c27df44d43ec626d34654c72`
- [NN/CORRECTIONS.md](NN/CORRECTIONS.md) — Git blob `09a072353e950aa718d71b65545018d8d26ed026`
- [NN/SHA256SUMS.txt](NN/SHA256SUMS.txt) — Git blob `47ebbc69c25770d18ffa001d2eb85c9f135a101c`
- [NN/README.md](NN/README.md) — Git blob `3fca3b751c9abbfe9bbebdbeeb7f17fa71f4ea38`
- [NN/PACKAGE_CHECKS.json](NN/PACKAGE_CHECKS.json) — Git blob `586b03893b07d6aff8b6f1bb502abfdbcde4e1f1`
