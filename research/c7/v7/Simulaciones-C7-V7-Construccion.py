"""
C7 v7 — Motor 6: probabilidad de construccion de la primera demostracion (ruta M)
Monte Carlo de una corrida de fabricacion: N sitios implantados (23 x 23 = 529 por defecto), cada uno con una cadena
de pasos. Las probabilidades de cada paso NO son fijas: se muestrean de distribuciones Beta que representan la
incertidumbre de cada valor (media y rango indicados), de modo que el resultado es una distribucion y no un numero.

Paso (por sitio implantado)                         media   rango aprox.   base
  par NV formado por molecula 15N2+                  0.04    0.02-0.06      Yamamoto 2013 (medido)
  J >= 45 kHz dado el par                            0.50    0.40-0.60      Yamamoto 2013 (medido)
  clases de orientacion distintas                    0.75    exacto         4 ejes al azar
  aceptacion de carga (P + preseleccion)             0.92    0.85-0.95      Motor 3 v7 (modelo)
  T2 Hahn > 100 us a 5-10 nm de profundidad          0.70    0.40-0.90      Ohno 2012: > 100 us a ~5 nm (supuesto)
Factor por corrida (comun a todos los sitios):
  recocido sin degradar los pares                    0.85    0.60-0.98      supuesto (difusion, superficie)
Salida: numero de pares utiles por corrida; P(>= 1), P(>= 5), P(>= 10).
Nota: 16 pares utiles en una muestra son 16 dispositivos de dos qubits independientes (a 1 um no interactuan);
no forman un procesador de 32 qubits.
Seed 20261203 — MODEL.
"""
import csv, json, pathlib
import numpy as np

rng = np.random.default_rng(20261203)

def beta(media, lo, hi, n):
    # Beta con media dada y desvio ~ (hi - lo) / 4
    sd = (hi - lo) / 4
    k = media * (1 - media) / sd ** 2 - 1
    return rng.beta(media * k, (1 - media) * k, n)

def corrida(n_sitios, n_mc=200_000):
    p_par = beta(0.04, 0.02, 0.06, n_mc)
    p_J = beta(0.50, 0.40, 0.60, n_mc)
    p_carga = beta(0.92, 0.85, 0.95, n_mc)
    p_T2 = beta(0.70, 0.40, 0.90, n_mc)
    p_anneal = beta(0.85, 0.60, 0.98, n_mc)
    p_sitio = p_par * p_J * 0.75 * p_carga * p_T2
    ok_anneal = rng.random(n_mc) < p_anneal
    k = rng.binomial(n_sitios, p_sitio) * ok_anneal
    return {'sitios': n_sitios, 'p_sitio_media': round(float(p_sitio.mean()), 4),
            'pares_media': round(float(k.mean()), 2), 'pares_p5': int(np.percentile(k, 5)), 'pares_p95': int(np.percentile(k, 95)),
            'P_al_menos_1': round(float((k >= 1).mean()), 3), 'P_al_menos_5': round(float((k >= 5).mean()), 3),
            'P_al_menos_10': round(float((k >= 10).mean()), 3), 'P_al_menos_16': round(float((k >= 16).mean()), 3)}

if __name__ == "__main__":
    filas = [corrida(n) for n in (529, 730, 1600)]
    for f in filas: print(f)
    with pathlib.Path(__file__).with_suffix('.csv').open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
