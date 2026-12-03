"""
C7 v7 — Motor 1 corregido: pares verticales con orientacion NV y ancho de capa delta
Base: Simulaciones-C7-V6-Vertical.py (autor). Correcciones (validation/c7_v6_engines_check.py):
  1. Acople dipolar general, J = D0/r^3 [n1.n2 - 3(n1.r)(n2.r)], con los ejes NV n1, n2 y el vector del par r.
     El factor 2 colineal solo vale si r y ambos ejes son paralelos a [111]; un desvio lateral inclina r.
  2. La separacion vertical no es fija: cada capa delta tiene ancho medido por SIMS (Hughes et al., APL Mater. 11,
     021101, 2023): FWHM 3.55 nm (sigma 1.51 nm) en una muestra y 1.6 nm (sigma 0.68 nm) en otra.
     Escenarios adicionales 0.5 y 1.0 nm por capa.
  3. sigma_lat es el desvio lateral RELATIVO entre los dos NV, por eje.
  4. Dos rutas: 'alineado' (crecimiento sobre (111), 97% de NV en [111]) y 'aleatorio' (vacancias por haz, 4 ejes).
  5. Dos ventanas: 150-400 kHz (v5) y 45-400 kHz (par medido a 55 kHz con T2 0.65 ms, Yamamoto 2013).
  6. 'direccionable' = los dos NV en clases de orientacion distintas (Motor 2).
Seed 20261203 — MODEL, 0 prototipos.
"""
import csv, math, pathlib
import numpy as np
D0 = 52.07  # MHz nm^3
AX = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)
z = AX[0]; x = np.cross([0, 1, 0], z); x /= np.linalg.norm(x); y = np.cross(z, x)
EJES = AX @ np.vstack([x, y, z]).T  # marco local: [111] = z, normal a la placa (111)

def eval_vertical(sigma_lat, sigma_capa=1.51, ruta='alineado', p_alin=0.97, N=1_000_000, seed=20261203):
    rng = np.random.default_rng(seed)
    dz = 7.5 + rng.normal(0, sigma_capa, N) - rng.normal(0, sigma_capa, N)
    r = np.column_stack([rng.normal(0, sigma_lat, (N, 2)), dz])
    d = np.linalg.norm(r, axis=1); rh = r / d[:, None]
    if ruta == 'alineado':
        i1 = np.where(rng.random(N) < p_alin, 0, rng.integers(1, 4, N)); i2 = np.where(rng.random(N) < p_alin, 0, rng.integers(1, 4, N))
    else:
        i1, i2 = rng.integers(0, 4, N), rng.integers(0, 4, N)
    n1, n2 = EJES[i1], EJES[i2]
    J_kHz = np.abs(D0 / d ** 3 * (np.sum(n1 * n2, 1) - 3 * np.sum(n1 * rh, 1) * np.sum(n2 * rh, 1))) * 1e3
    w150 = (J_kHz >= 150) & (J_kHz <= 400); w45 = (J_kHz >= 45) & (J_kHz <= 400); dist = i1 != i2
    return {'ruta': ruta, 'sigma_capa_nm': round(sigma_capa, 2), 'sigma_lat_nm': sigma_lat,
            'd_median_nm': round(float(np.median(d)), 2), 'J_median_kHz': round(float(np.median(J_kHz)), 1),
            'J_IQR_low_kHz': round(float(np.percentile(J_kHz, 25)), 1), 'J_IQR_high_kHz': round(float(np.percentile(J_kHz, 75)), 1),
            'pass_150_400': round(float(w150.mean()), 3), 'pass_45_400': round(float(w45.mean()), 3),
            'pass_45_400_direccionable': round(float((w45 & dist).mean()), 3),
            'tCZ_median_us': round(float(np.median(1e3 / (2 * J_kHz))), 2)}

if __name__ == "__main__":
    filas = [eval_vertical(s, c, ruta) for ruta in ('alineado', 'aleatorio') for c in (0.5, 0.68, 1.0, 1.51) for s in (1.0, 2.0, 2.5, 3.0, 4.4)]
    out = pathlib.Path(__file__).with_suffix('.csv')
    with out.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
    for r in filas:
        if r['sigma_capa_nm'] == 1.51:
            print(f"{r['ruta']:9s} sigma_lat={r['sigma_lat_nm']} nm: J_med={r['J_median_kHz']} kHz, 150-400={r['pass_150_400']*100:.1f}%, 45-400={r['pass_45_400']*100:.1f}%, 45-400 y direccionable={r['pass_45_400_direccionable']*100:.1f}%")
