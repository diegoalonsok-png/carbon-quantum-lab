#!/usr/bin/env python3
"""Independent check of the author's C7 v6 engines (research/c7/v6/).

Engine 1 (Simulaciones-C7-V6-Vertical.py): vertical pairs with lateral offset.
  The engine keeps the collinear factor 2 for every pair and a fixed 7.5 nm vertical spacing.
  Check: (a) as written; (b) with the angular factor 1 - 3 cos^2(theta), cos(theta) = dz/d;
         (c) with (b) plus the measured delta-layer width (FWHM 3.55 nm per layer).
Engine 2 (Simulaciones-C7-V6-Orientacion.py): addressing by NV orientation class, B || [111].
  The engine uses 2*gamma*B*(2/3) = 37.33 MHz/mT. Check: exact ground-state Hamiltonian,
  H = D Sz^2 + gamma B (cos(th) Sz + sin(th) Sx); the addressing margin is the closest pair of lines
  of an aligned (th = 0) and a misaligned (th = 109.47 deg) NV.
Engine 3 (Simulaciones-C7-V6-Carga.py): logistic charge model; reproduced, plus lever-arm sensitivity.
Trade-off: collinear coupling needs parallel NV axes; orientation addressing needs different axes.
All MODEL. Run: python3 validation/c7_v6_engines_check.py
"""
import json, math, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / 'validation' / 'results'; OUT.mkdir(parents=True, exist_ok=True)
D0 = 52.07  # MHz nm^3 (validation/c7_validation.py: 52.066)
N = 1_000_000
SIG_LAYER = 3.55 / (2 * math.sqrt(2 * math.log(2)))
res = {'engine1': [], 'engine2': [], 'tradeoff': {}}

for s in (1.0, 2.0, 2.5, 3.0, 4.4):
    rng = np.random.default_rng(20261203)
    x, y = rng.normal(0, s, N), rng.normal(0, s, N)
    d = np.sqrt(7.5 ** 2 + x ** 2 + y ** 2)
    Ja = D0 * 2 / d ** 3 * 1e3
    Jb = np.abs(D0 * (1 - 3 * (7.5 / d) ** 2) / d ** 3) * 1e3
    dz = 7.5 + rng.normal(0, SIG_LAYER, N) - rng.normal(0, SIG_LAYER, N)
    dc = np.sqrt(dz ** 2 + x ** 2 + y ** 2)
    Jc = np.abs(D0 * (1 - 3 * (dz / dc) ** 2) / dc ** 3) * 1e3
    f = lambda J: round(float(((J >= 150) & (J <= 400)).mean()), 3)
    res['engine1'].append({'sigma_lat_nm': s, 'pass_engine_as_written': f(Ja), 'pass_with_angular_factor': f(Jb),
                           'pass_with_angular_factor_and_layer_width': f(Jc), 'J_median_kHz_full_model': round(float(np.median(Jc)), 1)})

Dzfs, gam = 2870.0, 28.025  # MHz, MHz/mT
Sz = np.diag([1, 0, -1]); Sx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / math.sqrt(2)
def lines(B, th):
    e = np.sort(np.linalg.eigvalsh(Dzfs * Sz @ Sz + gam * B * (math.cos(th) * Sz + math.sin(th) * Sx)))
    return e[1] - e[0], e[2] - e[0]
th = math.acos(-1 / 3)
for B in (1, 1.5, 2, 3, 5, 10):
    a, m = lines(B, 0), lines(B, th)
    sep = min(abs(p - q) for p in a for q in m)
    res['engine2'].append({'B_mT': B, 'closest_line_separation_MHz': round(sep, 1), 'engine_value_MHz': round(37.33 * B, 1), 'passes_P4_30MHz': bool(sep > 30)})

AX = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)
zz = AX[0]; xx = np.cross([0, 1, 0], zz); xx /= np.linalg.norm(xx); yy = np.cross(zz, xx); A = AX @ np.vstack([xx, yy, zz]).T
n1, n2 = A[0], A[1]
rz = A[0]  # pair vector along [111] in the local frame
res['tradeoff']['factor_mixed_orientation_vertical_pair'] = round(float(n1 @ n2 - 3 * (n1 @ rz) * (n2 @ rz)), 3)
res['tradeoff']['J_mixed_orientation_7p5nm_kHz'] = round(D0 * abs(res['tradeoff']['factor_mixed_orientation_vertical_pair']) / 7.5 ** 3 * 1e3, 1)
rng = np.random.default_rng(20261203)
for route in ('V1_random_axes', 'V2_aligned_97pct'):
    dz = 7.5 + rng.normal(0, SIG_LAYER, N) - rng.normal(0, SIG_LAYER, N)
    rv = np.column_stack([rng.normal(0, 2.5, (N, 2)), dz]); d = np.linalg.norm(rv, axis=1); rh = rv / d[:, None]
    if route.startswith('V1'):
        i1, i2 = rng.integers(0, 4, N), rng.integers(0, 4, N)
    else:
        i1 = np.where(rng.random(N) < .97, 0, rng.integers(1, 4, N)); i2 = np.where(rng.random(N) < .97, 0, rng.integers(1, 4, N))
    a1, a2 = A[i1], A[i2]
    J = np.abs(D0 / d ** 3 * (np.sum(a1 * a2, 1) - 3 * np.sum(a1 * rh, 1) * np.sum(a2 * rh, 1))) * 1e3
    diff = i1 != i2
    for lo in (150, 45):
        ok = (J >= lo) & (J <= 400)
        res['tradeoff'][f'{route}_sigma2.5_J{lo}-400'] = {'P_J': round(float(ok.mean()), 3), 'P_J_and_orientation_addressable': round(float((ok & diff).mean()), 3)}

# Sensitivity to the delta-layer width (suggestion: sigma_z 0.5-1 nm). Aligned collinear pair and mixed-orientation pair.
res['sigma_layer_sensitivity'] = []
for sl in (0.5, 1.0, SIG_LAYER):
    for s in (1.0, 2.0, 2.5, 3.0):
        rng = np.random.default_rng(20261203)
        dz = 7.5 + rng.normal(0, sl, N) - rng.normal(0, sl, N)
        rv = np.column_stack([rng.normal(0, s, (N, 2)), dz]); d = np.linalg.norm(rv, axis=1); rh = rv / d[:, None]
        Jal = np.abs(D0 / d ** 3 * (1 - 3 * (rh @ n1) ** 2)) * 1e3
        Jmx = np.abs(D0 / d ** 3 * (n1 @ n2 - 3 * (rh @ n1) * (rh @ n2))) * 1e3
        w = lambda J, lo: round(float(((J >= lo) & (J <= 400)).mean()), 3)
        res['sigma_layer_sensitivity'].append({'sigma_layer_nm': round(sl, 2), 'sigma_lat_nm': s,
            'aligned_J150_400': w(Jal, 150), 'aligned_J45_400': w(Jal, 45), 'mixed_J45_400': w(Jmx, 45),
            'mixed_J_median_kHz': round(float(np.median(Jmx)), 1)})

# Engine 3 (Simulaciones-C7-V6-Carga.py): logistic NV- fraction vs Fermi level, Ef = Ef0 + alpha*Vg + N(0, 80 meV).
# Reproduce its medians and test the sensitivity to the gate lever arm alpha (a free parameter of the model).
def nv3(Ef0, cap, Vg, alpha=0.25, seed=20261203, n=500_000):
    r = np.random.default_rng(seed)
    return float(np.median(cap / (1 + np.exp(-(Ef0 + alpha * Vg + r.normal(0, 0.08, n)) / 0.18))))
DOP = {'intrinsic': (0.10, 0.96), 'P': (0.55, 0.99), 'B': (-0.45, 0.95)}
res['engine3'] = {'median_NV_minus_pct': {k: {f'{v:+d}V': round(100 * nv3(*DOP[k], v), 1) for v in (-2, 0, 1, 2)} for k in DOP},
                  'P_doped_lever_arm_sensitivity_pct': {f'alpha={a}': {f'{v:+d}V': round(100 * nv3(*DOP['P'], v, a), 1) for v in (0, 1, 2)} for a in (0.05, 0.10, 0.25)},
                  'intrinsic_Ef0_for_75pct_at_0V_eV': round(float(0.18 * math.log(0.75 / (0.96 - 0.75))), 3)}

# Author's Monte Carlo for vertical delta-doped pairs (sent 3 Dec 2026): relative z ~ N(7.5, sigma_z),
# lateral offset per axis ~ N(0, 2 sigma_lat^2), collinear NV axes. Reproduced with the author's code path.
res['author_mc_vertical'] = []
for sz, sl in ((0.5, 1.5), (0.8, 2.5), (1.0, 3.5)):
    r = np.random.default_rng(20261203); n = 2_000_000
    z = np.clip(r.normal(7.5, sz, n), 0.5, None)
    dx = r.normal(0, math.sqrt(2) * sl, n); dy = r.normal(0, math.sqrt(2) * sl, n)
    d2 = z ** 2 + dx ** 2 + dy ** 2; J = 52.07e3 * np.abs(1 - 3 * z ** 2 / d2) / d2 ** 1.5
    w = lambda lo: round(float(((J >= lo) & (J <= 400)).mean()), 3)
    res['author_mc_vertical'].append({'sigma_z_nm': sz, 'sigma_lat_nm_per_NV': sl, 'J_median_kHz': round(float(np.median(J)), 1),
        'pass_150_400': w(150), 'P_cell_0.834x': round(0.834 * w(150), 3), 'pass_45_400': w(45),
        'author_table_pass_150_400': {(0.5, 1.5): 0.684, (0.8, 2.5): 0.512, (1.0, 3.5): 0.385}[(sz, sl)]})
(OUT / 'c7-v6-engines-check.json').write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=1))
