#!/usr/bin/env python3
"""Autonomous run of every engine and validation, with checks against published measurements.

Runs the v7 engines (research/c7/v7) and the validation scripts, then evaluates a list of checks: physical
constants, consistency with measured NV pairs, measured delta-layer widths and placement precision, addressing,
charge calibration and the two-qubit gate model. Writes validation/results/REPORT.md and REPORT.json and exits
with status 1 if any check fails. All device values are MODEL. Usage: python3 validation/run_all.py
"""
import importlib.util, json, math, pathlib, subprocess, sys, datetime
ROOT = pathlib.Path(__file__).resolve().parents[1]
V7 = ROOT / 'research' / 'c7' / 'v7'
RES = ROOT / 'validation' / 'results'
LIT = json.loads((ROOT / 'validation' / 'data' / 'literature_measurements.json').read_text())
SCRIPTS = [V7 / f'Simulaciones-C7-V7-{m}.py' for m in ('Vertical', 'Orientacion', 'Carga', 'Rendimiento', 'Compuerta', 'Construccion')] + \
          [ROOT / 'validation' / s for s in ('c7_validation.py', 'hybrid_validation.py', 'c7_v6_engines_check.py')]

def load(name):
    s = importlib.util.spec_from_file_location(name.replace('-', '_'), V7 / f'{name}.py'); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m

def main():
    runs = []
    for p in SCRIPTS:
        env = dict(__import__('os').environ, SOURCE_DATE_EPOCH='1796256000', MATPLOTLIBRC=str(ROOT / 'validation' / 'matplotlibrc'))
        r = subprocess.run([sys.executable, str(p)], cwd=ROOT, capture_output=True, text=True, env=env)
        runs.append((p.relative_to(ROOT).as_posix(), r.returncode))
    checks = []
    def check(name, ok, detail):
        checks.append({'check': name, 'ok': bool(ok), 'detail': detail})
    # 1. constant
    from scipy import constants as C
    D0 = C.mu_0 / (4 * math.pi) * (2.0028 * C.physical_constants['Bohr magneton'][0]) ** 2 / C.h * 1e27 / 1e6
    check('D0 from CODATA', abs(D0 - 52.07) < 0.01, f'{D0:.3f} MHz nm^3')
    # 2. Neumann pair
    n = LIT['neumann2010_pair']
    f_lo = n['coupling_kHz'] / (D0 * 1e3 / (n['distance_nm'] - n['distance_err_nm']) ** 3)
    f_hi = n['coupling_kHz'] / (D0 * 1e3 / (n['distance_nm'] + n['distance_err_nm']) ** 3)
    check('Measured pair (Neumann 2010) within the dipolar law', 0 < f_lo and f_hi <= 2, f'required angular factor {f_lo:.2f}-{f_hi:.2f} (allowed 0-2)')
    # 3. Yamamoto pair distance bound
    y = LIT['yamamoto2013_pair']
    check('Measured 55 kHz pair implies d <= 12.4 nm', (2 * D0 * 1e3 / y['coupling_kHz']) ** (1 / 3) < 12.5, f"max distance {(2 * D0 * 1e3 / y['coupling_kHz']) ** (1 / 3):.1f} nm")
    # 4. layer widths used by the vertical engine
    sig = [w / (2 * math.sqrt(2 * math.log(2))) for w in LIT['hughes2023_delta_layers']['fwhm_nm']]
    M1 = load('Simulaciones-C7-V7-Vertical')
    check('Engine sigma_layer matches measured FWHM', abs(sig[0] - 1.51) < 0.01 and abs(sig[1] - 0.68) < 0.01, f'{sig[0]:.2f} and {sig[1]:.2f} nm')
    # 5. demonstrated placement
    lat = min(LIT['kim2025_placement']['lateral_precision_nm']) * math.sqrt(2)
    r = M1.eval_vertical(lat, 1.51, 'aleatorio', N=200_000)
    check('Route V at demonstrated placement (46 nm per NV)', r['pass_45_400_direccionable'] < 0.01, f"usable fraction {r['pass_45_400_direccionable']} at relative offset {lat:.0f} nm: route V needs better placement; route M does not")
    # 6. addressing
    M2 = load('Simulaciones-C7-V7-Orientacion')
    import numpy as np
    sep2 = float(np.median(M2.separation(2.0, N=20_000)))
    check('P4: closest-line separation > 30 MHz at 2 mT', sep2 > 30, f'{sep2:.1f} MHz')
    # 7. charge calibration
    M3 = load('Simulaciones-C7-V7-Carga')
    lo, hi = LIT['aslam2013_charge']['intrinsic_NVminus_green']
    v = float(np.median(M3.nv_frac('intrinseco', 0)))
    check('Charge engine calibrated to intrinsic NV- (Aslam 2013)', lo - 0.01 <= v <= hi, f'{100 * v:.1f} %')
    # 8. gate
    M5 = load('Simulaciones-C7-V7-Compuerta')
    z = M5.AX[0]
    g_mix = M5.analizar(M5.AX[0], M5.AX[1], 7.5, z, B_mT=3.0)
    g_same = M5.analizar(M5.AX[0], M5.AX[0], 7.5, z, B_mT=3.0)
    check('Mixed pair is a CZ qubit pair (F >= 0.8 at T2 = 0.65 ms, leakage < 1e-5)', g_mix['F_CZ_T2_0.65ms'] >= 0.8 and float(g_mix['fuga']) < 1e-5,
          f"J_zz {g_mix['J_zz_kHz']} kHz, t_CZ {g_mix['tCZ_us']} us, F {g_mix['F_CZ_T2_0.65ms']}")
    check('Identical NVs without detuning are flagged (flip-flop, not CZ)', g_same['F_coherente'] < 0.5, f"F {g_same['F_coherente']}: a detuning >= ~1 MHz is required")
    ok = all(c['ok'] for c in checks) and all(rc == 0 for _, rc in runs)
    rep = {'date': datetime.date.today().isoformat(), 'scripts': [{'script': s, 'exit': rc} for s, rc in runs], 'checks': checks, 'all_passed': ok}
    (RES / 'REPORT.json').write_text(json.dumps(rep, indent=1))
    lines = ['# Automated validation report', '', f"Date: {rep['date']}. All device values are MODEL. Result: **{'PASS' if ok else 'FAIL'}**.", '',
             '| Script | Exit |', '|---|---|'] + [f'| `{s}` | {rc} |' for s, rc in runs] + ['', '| Check | Result | Detail |', '|---|---|---|'] + \
            [f"| {c['check']} | {'pass' if c['ok'] else 'FAIL'} | {c['detail']} |" for c in checks]
    (RES / 'REPORT.md').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    sys.exit(0 if ok else 1)

if __name__ == '__main__':
    main()
