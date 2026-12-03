"""
C7 v7 — Motor 3 corregido: carga NV- con capa n (fosforo) + gate + preseleccion single-shot
Base: Simulaciones-C7-V6-Carga.py (autor). Correcciones:
  1. Intrinseco calibrado al valor medido bajo luz verde (75%, Aslam 2013) a Vg = 0: Ef0 = 0.23 eV (v6: 0.10).
  2. El brazo de palanca alpha del gate no esta fijado por una geometria: se informa para 0.05, 0.10 y 0.25 eV/V.
  3. P3 (>= 97%) se evalua despues de preseleccion por lectura de carga single-shot con fidelidad F (0.90-0.99,
     supuesto); el costo en rendimiento es la fraccion aceptada.
     P(NV- | aceptado) = p F / [p F + (1-p)(1-F)],  aceptacion = p F + (1-p)(1-F).
Modelo logistico NV- = cap / (1 + exp(-Ef/0.18)), desorden 80 meV. Seed 20261203 — MODEL.
"""
import csv, pathlib
import numpy as np
DOP = {'P': (0.55, 0.99), 'intrinseco': (0.23, 0.96), 'B': (-0.45, 0.95)}

def nv_frac(doping, Vg, alpha=0.25, N=500_000, seed=20261203):
    Ef0, cap = DOP[doping]; rng = np.random.default_rng(seed)
    return cap / (1 + np.exp(-(Ef0 + alpha * Vg + rng.normal(0, 0.08, N)) / 0.18))

if __name__ == "__main__":
    filas = []
    for doping in DOP:
        for alpha in (0.05, 0.10, 0.25):
            for Vg in (-2, 0, 1, 2):
                p = float(np.median(nv_frac(doping, Vg, alpha)))
                fila = {'dopaje': doping, 'alpha_eV_por_V': alpha, 'Vg_V': Vg, 'NV_med_pct': round(100 * p, 1)}
                for F in (0.90, 0.95, 0.99):
                    acc = p * F + (1 - p) * (1 - F)
                    fila[f'NV_postsel_F{int(F*100)}_pct'] = round(100 * p * F / acc, 1); fila[f'aceptacion_F{int(F*100)}'] = round(acc, 3)
                filas.append(fila)
    with pathlib.Path(__file__).with_suffix('.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
    for r in filas:
        if r['Vg_V'] in (0, 1) and r['alpha_eV_por_V'] in (0.05, 0.25):
            print(r)
