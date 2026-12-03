# Data dictionary — C7 data files (Zenodo v4/v5)

The CSV files in this folder keep their original Spanish names and column headers so that they stay byte-identical to the files deposited on Zenodo (MD5 checksums are verified by `validation/c7_validation.py`). This dictionary gives the English meaning of every file and column. All values are MODEL outputs; nothing here is a measurement.

## Files

| File | English name | Content |
|---|---|---|
| `Cadena-Probabilidades.csv` | probability_chain | Fabrication steps and the probability assigned to each (chip or cell level) |
| `C7v2-32celdas-Pareja78.csv` | grid_32_cells_pair_7_8nm | 32-cell grid: pair distance, orientation factor, J, CZ time, T₂, CZ fidelity |
| `C7v2-Barrido-36.csv` | sweep_36 | 36-case sweep of pair distance, orientation and T₂ |
| `Escenarios-PyTorch.csv` | pytorch_scenarios | 15 PyTorch scenarios: coupling, fidelity, cell probabilities, score |
| `../v6/Simulaciones-C7-V6-Vertical.csv` | v6_vertical_engine | Author's v6 vertical-pair engine output |
| `../v6/Simulaciones-C7-V6-Orientacion.csv` | v6_orientation_engine | Author's v6 orientation-addressing engine output |

## Columns

| Column | English | Unit |
|---|---|---|
| Paso | Step | — |
| P | Probability | 0–1 |
| Nivel | Level (Chip / Celda = cell) | — |
| Celda | Cell identifier | — |
| Dist_pareja_nm | NV–NV pair distance | nm |
| Orientacion | Relative orientation of the two NV axes | — |
| Factor_orient | Dipolar orientation factor \|1 − 3cos²θ\| (or its generalisation) | — |
| J_Hz, J_kHz | Dipolar coupling | Hz, kHz |
| t_CZ_us | Controlled-phase gate time, 1/(2J) | µs |
| T2_us | Hahn-echo coherence time | µs |
| Fid_CZ_% | CZ gate fidelity (model) | % |
| Fid_Bell_% | Bell-state fidelity (model) | % |
| Viable_Fid90 | Cell reaches CZ fidelity ≥ 90 % | boolean |
| Screening_cond | Screening condition factor | — |
| Dephasing | Dephasing factor during the gate | — |
| Entrelaz_termico_% | Thermal entanglement | % |
| Optimo | Selected as optimum | boolean |
| Escenario | Scenario name | — |
| P_quedarse | Probability that the defect stays in its cell | 0–1 |
| P_celda_base | Base cell success probability | 0–1 |
| P_celda_eff | Effective cell success probability | 0–1 |
| Media_celdas | Mean number of working cells | — |
| k_req | Required number of working cells | — |
| P_exito | Probability of reaching k_req | 0–1 |
| Score | Composite score (author's definition) | — |
| Construible | Constructible under the scenario's criteria | boolean |
| n_celdas | Number of cells | — |
| Reintento | Number of retries | — |
| Carga | NV⁻ charge-state probability | 0–1 |
| sigma_lat_nm | Lateral offset standard deviation | nm |
| d_median_nm | Median pair distance | nm |
| J_median_kHz, J_IQR_low_kHz, J_IQR_high_kHz | Median and interquartile range of J | kHz |
| pass_frac | Fraction of pairs in the J window | 0–1 |
| tCZ_median_us | Median CZ time | µs |
| yield_effective | Effective yield (author's definition) | 0–1 |
| B_mT | Bias field along [111] | mT |
| sep_median_MHz, sep_p5_MHz | Median and 5th-percentile line separation (engine definition) | MHz |
| frac_gt30MHz, frac_gt50MHz | Fraction above 30 / 50 MHz | 0–1 |
