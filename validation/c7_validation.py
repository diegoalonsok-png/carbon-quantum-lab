#!/usr/bin/env python3
"""Independent validation of the quantitative claims in C7 v2 / v2.1 (Zenodo v4 and v5).

Every number is recomputed from physical constants, the author's own deposited CSV files,
or published measurements. Nothing here is a measurement of a fabricated device.

Run:  python3 validation/c7_validation.py          (numpy, scipy, matplotlib)
Out:  validation/results/c7-validation.json  and  validation/results/*.svg
"""
import csv, hashlib, json, math, pathlib

import numpy as np
from scipy import constants as C
from scipy.stats import norm

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / 'research' / 'c7' / 'today'
OUT = ROOT / 'validation' / 'results'
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261203)
N_MC = 2_000_000

# MD5 checksums published in the Zenodo records v4 (10.5281/zenodo.24767587) and v5 (10.5281/zenodo.24776619).
ZENODO_MD5 = {
    'C7v2-32celdas-Pareja78.csv': 'e9af1ec17b6d0ebcfeab9dad5eaceb2f',
    'C7v2-Barrido-36.csv': '766de5576792a5e367313fa0e2c24edc',
    'Cadena-Probabilidades.csv': '655c5e9936d0c6e28eaa6ffc642ac26c',
    'Escenarios-PyTorch.csv': 'ae3bca5623e498c80b99794216a3806d',
}


def md5(path):
    return hashlib.md5(path.read_bytes()).hexdigest()


def rows(name):
    with open(DATA / name, newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------- 1. Dipolar constant
# Secular dipolar coupling between two NV electron spins with parallel quantisation axes:
#   J(d, theta) = D0 * (1 - 3 cos^2 theta) / d^3,   D0 = mu0 (g muB)^2 / (4 pi h)
g = 2.0028
D0_Hz_m3 = C.mu_0 / (4 * math.pi) * (g * C.physical_constants['Bohr magneton'][0]) ** 2 / C.h
D0 = D0_Hz_m3 * 1e27  # Hz nm^3


def J_kHz(d_nm, factor):
    return D0 * factor / d_nm ** 3 / 1e3


check = {}
check['dipolar_constant_MHz_nm3'] = round(D0 / 1e6, 3)
check['J_7p5nm_kHz'] = {
    'collinear_theta0_factor2': round(J_kHz(7.5, 2), 1),
    'perpendicular_theta90_factor1': round(J_kHz(7.5, 1), 1),
    'paper_value': 246.5,
}
check['J_7p2nm_kHz'] = {'collinear_factor2': round(J_kHz(7.2, 2), 1), 'perpendicular_factor1': round(J_kHz(7.2, 1), 1)}

# ---------------------------------------------------------------- 2. Author CSVs: internal consistency
files = {n: {'md5_repo': md5(DATA / n), 'md5_zenodo': h, 'identical': md5(DATA / n) == h} for n, h in ZENODO_MD5.items()}
check['data_integrity'] = files

grid = rows('C7v2-32celdas-Pareja78.csv')
dev = []
for r in grid:
    d, f, J = float(r['Dist_pareja_nm']), float(r['Factor_orient']), float(r['J_kHz'])
    tcz = float(r['t_CZ_us'])
    # distances are rounded to 0.1 nm in the CSV: J is compared against the range allowed by that rounding
    lo, hi = J_kHz(d + 0.05, f), J_kHz(d - 0.05, f)
    dev.append({'cell': r['Celda'], 'J_csv': J, 'J_recomputed_range': [round(lo, 1), round(hi, 1)], 'J_ok': lo * 0.995 <= J <= hi * 1.005,
                'tCZ_csv': tcz, 'tCZ_1_over_2J': round(1e3 / (2 * J), 2), 'tCZ_ok': abs(tcz - 1e3 / (2 * J)) < 0.02})
check['grid_32_cells'] = {
    'cells': len(dev),
    'J_consistent_with_formula': sum(x['J_ok'] for x in dev),
    'tCZ_consistent_with_1_over_2J': sum(x['tCZ_ok'] for x in dev),
    'cells_with_Fid_CZ_ge_90pct': sum(float(r['Fid_CZ_%']) >= 90 for r in grid),
    'max_Fid_CZ_pct': max(float(r['Fid_CZ_%']) for r in grid),
    'orientation_factors_used': sorted({float(r['Factor_orient']) for r in grid}),
    'detail': dev,
}

chain = rows('Cadena-Probabilidades.csv')
p_cell = math.prod(float(r['P']) for r in chain if r['Nivel'] == 'Celda')
p_chip = math.prod(float(r['P']) for r in chain if r['Nivel'] == 'Chip')
check['probability_chain'] = {
    'P_chip_steps_product': round(p_chip, 4),
    'P_cell_all_steps_product': round(p_cell, 4),
    'note': 'Product of every per-cell step in Cadena-Probabilidades.csv; compare with P_celda_base in Escenarios-PyTorch.csv.',
}
scen = rows('Escenarios-PyTorch.csv')
check['scenarios'] = [{k: r[k] for k in ('Escenario', 'J_kHz', 'Fid_CZ_%', 'P_celda_base', 'P_celda_eff', 'Score')} for r in scen[:4]]

# ---------------------------------------------------------------- 3. Error budget (v5, section 4)
factors = {'decoherence': 0.982, 'charge': 0.97, 'readout': 0.98, 'addressing': 0.97, 'calibration': 0.99}
prod = math.prod(factors.values())
check['error_budget'] = {
    'factors': factors,
    'product_pct': round(100 * prod, 2),
    'paper_before_postselection_pct': 89.5,
    'paper_after_postselection_pct': 94.7,
    'note': 'None of the five factors depends on J, so post-selecting on J cannot raise this product; '
            '94.7 % requires a separate, explicitly stated model (e.g. an infidelity term for mis-calibrated J that is removed by post-selection).',
}
# decoherence factor implied by T2 and tCZ (Hahn-type exponential, two qubits)
for T2 in (300, 420, 500):
    t = 1e3 / (2 * 246.5)
    check.setdefault('decoherence_two_qubits_exp', {})[f'T2_{T2}us'] = round(math.exp(-2 * t / T2), 4)

# ---------------------------------------------------------------- 4. Uncertainty: J distribution and post-selection yield
window = (150.0, 400.0)  # kHz, from v5
sigma, mu = 4.4, 7.5


def d_window(factor):
    return ((D0 * factor / (window[1] * 1e3)) ** (1 / 3), (D0 * factor / (window[0] * 1e3)) ** (1 / 3))


mc = {}
for label, fac in (('collinear_factor2', 2.0), ('perpendicular_factor1', 1.0)):
    a, b = d_window(fac)
    analytic = norm.cdf(b, mu, sigma) - norm.cdf(a, mu, sigma)
    truncated = analytic / (1 - norm.cdf(0.5, mu, sigma))  # discard unphysical d < 0.5 nm
    mc[label] = {'d_window_nm': [round(a, 2), round(b, 2)], 'P_J_in_window': round(analytic, 3), 'P_J_in_window_truncated': round(truncated, 3)}

# isotropic pair direction, parallel NV axes (worst realistic case when the pair vector is not engineered)
d = RNG.normal(mu, sigma, N_MC)
d = d[d > 0.5]
cos_t = RNG.uniform(-1, 1, d.size)
J = np.abs(D0 * (1 - 3 * cos_t ** 2) / d ** 3) / 1e3
mc['isotropic_direction'] = {'P_J_in_window': round(float(np.mean((J >= window[0]) & (J <= window[1]))), 3),
                             'P_J_below_10kHz': round(float(np.mean(J < 10)), 3)}
J2 = D0 * 2 / d ** 3 / 1e3
mc['collinear_quantiles_kHz'] = {q: round(float(np.quantile(J2, p)), 1) for q, p in (('p05', .05), ('p25', .25), ('p50', .5), ('p75', .75), ('p95', .95))}
mc['paper_claim_pass_fraction'] = '0.35-0.40 (v5 section 2)'
mc['paper_claim_J_range_kHz'] = '70 to >800 (v5 section 2)'
# what sigma_d would be needed for the paper's 38 % pass fraction (collinear geometry)
a, b = d_window(2.0)
need = next(s for s in np.arange(0.2, 6, 0.01) if norm.cdf(b, mu, s) - norm.cdf(a, mu, s) <= 0.38)
mc['sigma_d_for_38pct_collinear_nm'] = round(float(need), 2)
check['postselection'] = mc
check['effective_cell_probability'] = {'paper': '0.834 x 0.38 = 0.317', 'with_collinear_pass_fraction': round(0.834 * mc['collinear_factor2']['P_J_in_window'], 3)}

# ---------------------------------------------------------------- 5. Spectral addressing by Stark shift
# NV ground-state spin: d_par = 0.35 Hz cm/V, d_perp = 17 Hz cm/V (Van Oort & Glasbeek 1990; Dolde et al. 2011)
d_par, d_perp = 0.35, 17.0
stark = {}
for target in (30e6, 50e6):
    stark[f'{int(target/1e6)}MHz'] = {
        'E_transverse_MV_per_cm': round(target / d_perp / 1e6, 2),
        'E_axial_MV_per_cm': round(target / d_par / 1e6, 1),
        'voltage_across_20nm_cell_V_transverse': round(target / d_perp * 20e-7, 1),
    }
stark['measured_reference'] = 'Dolde et al. 2011: 28.4 kHz shift at ~3 kV/cm'
stark['diamond_breakdown_MV_per_cm'] = '~10 (intrinsic, literature range)'
check['stark_addressing'] = stark

# ---------------------------------------------------------------- 6. Charge state
check['charge_state'] = {
    'paper_assumption': 0.97,
    'intrinsic_optical_steady_state_max': '<= 0.75 (Aslam et al. 2013), ~0.80 at 532 nm (Doi et al. 2016)',
    'n_type_phosphorus': 'near-pure NV- under illumination (Doi et al. 2016)',
    'p_type_boron': 'acceptors lower the Fermi level and favour NV0/NV+; a B-doped barrier works against NV- stability',
}

(OUT / 'c7-validation.json').write_text(json.dumps(check, indent=2, ensure_ascii=False))

# ---------------------------------------------------------------- figures
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family': 'serif', 'font.size': 10, 'svg.fonttype': 'none'})
fig, ax = plt.subplots(figsize=(6.2, 3.8))
dd = np.linspace(4, 14, 400)
ax.fill_between(dd, window[0], window[1], color='#d9e6f2', label='Post-selection window 150-400 kHz')
ax.plot(dd, J_kHz(dd, 2), color='#10345b', lw=2, label=r'Collinear pair ($\theta=0$, factor 2)')
ax.plot(dd, J_kHz(dd, 1), color='#b6a06a', lw=2, ls='--', label=r'Perpendicular pair ($\theta=90^\circ$, factor 1)')
ax.scatter([float(r['Dist_pareja_nm']) for r in grid], [float(r['J_kHz']) for r in grid], s=14, color='#8a1c1c', zorder=3, label='Author CSV, 32 cells')
ax.axvspan(mu - sigma, mu + sigma, color='#eee', zorder=0, label=r'$d = 7.5 \pm 4.4$ nm (1$\sigma$, v5)')
ax.set_yscale('log'); ax.set_xlabel('NV-NV distance d (nm)'); ax.set_ylabel('Dipolar coupling |J| (kHz)')
ax.set_title(f'J(d) with D0 = {D0/1e6:.2f} MHz nm$^3$', fontsize=10)
ax.legend(fontsize=7.5, frameon=False, loc='upper right'); fig.tight_layout(); fig.savefig(OUT / 'fig-J-vs-distance.svg'); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.2, 3.6))
bins = np.logspace(0, 4, 90)
ax.hist(J2, bins=bins, density=True, color='#10345b', alpha=.75, label='Collinear pairs')
ax.hist(J, bins=bins, density=True, histtype='step', color='#b6a06a', lw=1.5, label='Isotropic pair direction')
ax.axvspan(*window, color='#d9e6f2', alpha=.7, label='Window 150-400 kHz')
ax.set_xscale('log'); ax.set_xlabel('|J| (kHz)'); ax.set_ylabel('Probability density')
ax.set_title(r'Monte Carlo, $d \sim \mathcal{N}(7.5, 4.4)$ nm, $2\times10^6$ pairs', fontsize=10)
ax.legend(fontsize=7.5, frameon=False); fig.tight_layout(); fig.savefig(OUT / 'fig-J-distribution.svg'); plt.close(fig)

print(json.dumps({k: check[k] for k in ('dipolar_constant_MHz_nm3', 'J_7p5nm_kHz', 'error_budget', 'postselection', 'stark_addressing')}, indent=1)[:4000])
print('grid', {k: v for k, v in check['grid_32_cells'].items() if k != 'detail'})
print('chain', check['probability_chain'])
print('integrity', {k: v['identical'] for k, v in files.items()})
