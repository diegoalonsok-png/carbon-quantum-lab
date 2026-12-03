"""
C7 v7 — Motor 4: rendimiento integrado por sitio, con factores compatibles entre si
Combina los motores 1-3 v7 sin contar dos veces la orientacion:
  P(par util) = P_ocupacion x P_cadena x P(J en ventana Y clases distintas) x aceptacion de carga
  - P(J y direccionable) sale del Motor 1 en una sola muestra (no se multiplica por un factor de orientacion aparte).
  - Ruta V1 (haz): ocupacion Poisson, a lo sumo e^-2 = 0.135 de tener exactamente un NV por capa.
  - Ruta M (molecula 15N2 + columna de vacancias): 4% de pares por molecula, la mitad con J > 45 kHz (Yamamoto 2013);
    ejes aleatorios -> 3/4 en clases distintas. La cadena 0.834 no se aplica: la tasa medida ya la incluye.
Seed 20261203 — MODEL.
"""
import importlib.util, pathlib, csv
aqui = pathlib.Path(__file__).parent
def cargar(n):
    s = importlib.util.spec_from_file_location(n, aqui / f'{n}.py'); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
M1 = cargar('Simulaciones-C7-V7-Vertical'); M3 = cargar('Simulaciones-C7-V7-Carga')
import numpy as np
if __name__ == "__main__":
    p = float(np.median(M3.nv_frac('P', 1, 0.10))); F = 0.95; acc = p * F + (1 - p) * (1 - F)
    filas = []
    for capa in (1.51, 0.68):
      for s in (2.0, 2.5, 3.0):
        r = M1.eval_vertical(s, capa, 'aleatorio')
        por_ocupado = 0.834 * r['pass_45_400_direccionable'] * acc
        filas.append({'ruta': 'V1 haz', 'sigma_capa_nm': capa, 'sigma_lat_nm': s, 'P_J45_y_direccionable': r['pass_45_400_direccionable'], 'aceptacion_carga': round(acc, 3),
                      'por_sitio_ocupado': round(por_ocupado, 3), 'por_sitio_escrito': round(0.135 * por_ocupado, 4),
                      'sitios_para_10_pares': int(np.ceil(10 / (0.135 * por_ocupado)))})
    m = 0.04 * 0.5 * 0.75 * acc
    filas.append({'ruta': 'M molecular', 'sigma_capa_nm': '', 'sigma_lat_nm': '', 'P_J45_y_direccionable': round(0.5 * 0.75, 3), 'aceptacion_carga': round(acc, 3),
                  'por_sitio_ocupado': '', 'por_sitio_escrito': round(m, 4), 'sitios_para_10_pares': int(np.ceil(10 / m))})
    with pathlib.Path(__file__).with_suffix('.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
    for r in filas: print(r)
