# C7 v8 — Engines, Masked Parallel Implantation ("Serigraphy"), Scalability and Costs

**Sensor, Ring and Grid as Design Proposals.** Supplement to C7 v7 (concept DOI 10.5281/zenodo.24736371). Does not overwrite v1.1, v4, v5, v6 or v7.

Author: Diego A. Kurilo, Carbon Quantum Lab, Buenos Aires (diegoalonsok@gmail.com). License: CC BY 4.0. Date: 3 December 2026.

## Evidence boundary
- **MODEL**: every device number (computed by `c7_v8_engines.py`). 0 prototypes.
- **MEASURED**: component processes published by other groups (cited in the PDF).
- **HYPOTHESIS**: serigraphy process tests S1–S3; phononic protection (excluded from all success criteria).

## Corrections with respect to the earlier v8 draft
1. Rotating a 2–3 mT field does not rotate NV axes (zero-field splitting 2.87 GHz ≈ 100 mT); it is not an ON/OFF switch. Switching is by detuning and selective decoupling.
2. A planar ring cannot have θ = 0 on every bond. With axes along [111] normal to a (111) ring: J = +D0/d³ = 15.4 kHz (4 NVs, 15 nm) or 7.47 kHz (8 NVs, 19.1 nm).
3. Devices needing k good sites succeed with probability p_site^k; single-NV occupancy per aperture ≤ 1/e. Ring-8 and 3D grids are tier C (frontier), not fabrication phases.
4. Site counts for P ≥ 0.9: 164 (one pair), 1,013 (10 pairs), 5,312 (64 pairs); 4,624 sites give 64.7 pairs only on average.
5. S3 uses a two-thickness mask (or two energies): aperture diameter does not set depth.
6. Same-axis identical NVs need ≥ 1 MHz detuning for a CZ (flip-flop otherwise).
7. Engines are physical models, not heuristic formulas; the C7-64 (P2) cost items now add up to the total.

## Files
| File | Content |
|---|---|
| `C7-v8-engines-scalability-costs.pdf` | Manuscript (REVTeX, 3 pages, 1 figure, 10 references) |
| `C7-v8-engines-scalability-costs.docx` | Editable source of the manuscript, converted from LaTeX; equations are native Word equation objects (some viewers, e.g. LibreOffice, may not display them). **The PDF is the canonical version.** |
| `c7_v8_engines.py` | Engines: sensor, ring, grid, serigraphy, build statistics (Python 3, numpy; seed 20261203) |
| `c7-v8-engines.json` | Output of the engines |
| `fig-c7-v8.png` | Figure 1 |
| `Predictions.csv` | P1–P5, PR1–PR2, S1–S3 with thresholds |
| `Scalability.csv` | k, p_site, P(device), attempts for P ≥ 0.9, tier |
| `Costs.csv` | Itemised planning costs (USD, cash; not quotations) |
| `Timeline.csv` | Gated phases P0, S, P1–P4 |

Reproduce: `python3 c7_v8_engines.py outdir` → `outdir/c7-v8-engines.json`.

## Suggested Zenodo metadata
- Title: C7 v8: Engines, Masked Parallel Implantation ("Serigraphy"), Scalability and Costs — Sensor, Ring and Grid as Design Proposals
- Resource type: Publication / Preprint
- Keywords: NV center; diamond; dipolar coupling; masked ion implantation; electron-beam-induced etching; quantum sensing; scalability; cost estimate
- Related identifiers: is supplement to 10.5281/zenodo.24783183 (v7); is version of 10.5281/zenodo.24736371
- Repository: https://github.com/diegoalonsok-png/carbon-quantum-lab

Cite as: Kurilo, D. A. (2026). C7 v8: Engines, Masked Parallel Implantation ("Serigraphy"), Scalability and Costs — Sensor, Ring and Grid as Design Proposals. Zenodo. DOI assigned on publication.
