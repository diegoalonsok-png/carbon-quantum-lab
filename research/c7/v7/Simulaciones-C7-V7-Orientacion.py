"""
C7 v7 — Motor 2 corregido: direccionamiento por clase de orientacion NV
Base: Simulaciones-C7-V6-Orientacion.py (autor). Correccion:
  La separacion util para excitar un NV sin tocar al otro es la de las LINEAS MAS CERCANAS de las dos clases,
  calculada con el hamiltoniano exacto del estado fundamental H = D Sz^2 + gamma B.S (marco del NV).
  2*gamma*B*(2/3) es la diferencia entre los desdoblamientos +-1 de ambas clases, no el margen de direccionamiento.
  Ruido: B +- 0.1 mT, desalineacion del campo 1 grado (rms), corrimiento de linea por tension 1 MHz (rms).
  Las cuatro clases se evaluan: el NV alineado contra la clase desalineada mas cercana.
Seed 20261203 — MODEL.
"""
import csv, math, pathlib
import numpy as np
D, GAMMA = 2870.0, 28.025  # MHz, MHz/mT
AX = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)
Sz = np.diag([1., 0, -1]); Sx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / math.sqrt(2)

def lineas(B, cos_t):
    sin_t = np.sqrt(np.clip(1 - cos_t ** 2, 0, None))
    H = D * (Sz @ Sz)[None] + (GAMMA * B * cos_t)[:, None, None] * Sz[None] + (GAMMA * B * sin_t)[:, None, None] * Sx[None]
    e = np.linalg.eigvalsh(H); return np.stack([e[:, 1] - e[:, 0], e[:, 2] - e[:, 0]], 1)

def separation(B_mT, N=200_000, seed=20261203):
    rng = np.random.default_rng(seed)
    B = B_mT + rng.normal(0, 0.1, N)
    t = np.radians(rng.normal(0, 1.0, N)); p = rng.uniform(0, 2 * math.pi, N)
    perp = np.cross(AX[0], [1, 0, 0]); perp /= np.linalg.norm(perp); perp2 = np.cross(AX[0], perp)
    u = np.cos(t)[:, None] * AX[0] + np.sin(t)[:, None] * (np.cos(p)[:, None] * perp + np.sin(p)[:, None] * perp2)
    la = lineas(B, u @ AX[0]) + rng.normal(0, 1.0, (N, 2))
    sep = np.full(N, np.inf)
    for k in (1, 2, 3):
        lm = lineas(B, u @ AX[k]) + rng.normal(0, 1.0, (N, 2))
        sep = np.minimum(sep, np.abs(la[:, :, None] - lm[:, None, :]).min((1, 2)))
    return sep

if __name__ == "__main__":
    filas = []
    for B in (1, 1.5, 2, 3, 5, 10):
        s = separation(B)
        filas.append({'B_mT': B, 'sep_median_MHz': round(float(np.median(s)), 1), 'sep_p5_MHz': round(float(np.percentile(s, 5)), 1),
                      'frac_gt30MHz': round(float((s > 30).mean()), 4), 'frac_gt50MHz': round(float((s > 50).mean()), 4),
                      'valor_motor_v6_MHz': round(37.33 * B, 1)})
        print(f"B={B} mT -> sep {filas[-1]['sep_median_MHz']} MHz (p5 {filas[-1]['sep_p5_MHz']}), >30 MHz: {filas[-1]['frac_gt30MHz']*100:.1f}%  [v6: {filas[-1]['valor_motor_v6_MHz']}]")
    with pathlib.Path(__file__).with_suffix('.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
