# Automated validation report

Date: 2026-12-03. All device values are MODEL. Result: **PASS**.

| Script | Exit |
|---|---|
| `research/c7/v7/Simulaciones-C7-V7-Vertical.py` | 0 |
| `research/c7/v7/Simulaciones-C7-V7-Orientacion.py` | 0 |
| `research/c7/v7/Simulaciones-C7-V7-Carga.py` | 0 |
| `research/c7/v7/Simulaciones-C7-V7-Rendimiento.py` | 0 |
| `research/c7/v7/Simulaciones-C7-V7-Compuerta.py` | 0 |
| `research/c7/v7/Simulaciones-C7-V7-Construccion.py` | 0 |
| `validation/c7_validation.py` | 0 |
| `validation/hybrid_validation.py` | 0 |
| `validation/c7_v6_engines_check.py` | 0 |

| Check | Result | Detail |
|---|---|---|
| D0 from CODATA | pass | 52.066 MHz nm^3 |
| Measured pair (Neumann 2010) within the dipolar law | pass | required angular factor 0.69-0.83 (allowed 0-2) |
| Measured 55 kHz pair implies d <= 12.4 nm | pass | max distance 12.4 nm |
| Engine sigma_layer matches measured FWHM | pass | 1.51 and 0.68 nm |
| Route V at demonstrated placement (46 nm per NV) | pass | usable fraction 0.003 at relative offset 65 nm: route V needs better placement; route M does not |
| P4: closest-line separation > 30 MHz at 2 mT | pass | 34.8 MHz |
| Charge engine calibrated to intrinsic NV- (Aslam 2013) | pass | 75.1 % |
| Mixed pair is a CZ qubit pair (F >= 0.8 at T2 = 0.65 ms, leakage < 1e-5) | pass | J_zz 63.06 kHz, t_CZ 7.929 us, F 0.9903 |
| Identical NVs without detuning are flagged (flip-flop, not CZ) | pass | F 0.400014: a detuning >= ~1 MHz is required |
