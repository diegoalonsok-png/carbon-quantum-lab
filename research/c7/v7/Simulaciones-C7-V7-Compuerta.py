"""
C7 v7 — Motor 5: verificacion teorica de que el par NV es un registro de dos qubits
Hamiltoniano completo de dos espines S = 1 (9 x 9), sin aproximacion secular:
  H = sum_i [ D (n_i.S_i)^2 + gamma B.S_i + a_i (n_i.S_i) ] + (D0/r^3) [S1.S2 - 3 (S1.r)(S2.r)]
  D = 2870 MHz, gamma = 28.025 MHz/mT, D0 = 52.07 MHz nm^3, B a lo largo de [111].
  a_i: corrimiento de linea propio de cada NV (hiperfino 14N/15N, tension); su diferencia es la desintonia Delta.
Qubit de cada NV: los dos autoestados de menor energia de su hamiltoniano propio (ms = 0 y ms = -1 vestidos).
Se calcula, a partir de la diagonalizacion exacta:
  1. J_zz = E00 + E11 - E01 - E10 (fase condicional) y t_CZ = 1/(2 |J_zz|).
  2. La evolucion U(t_CZ) completa proyectada sobre el subespacio de qubits: fidelidad media de compuerta frente
     a CZ con fases locales libres. Incluye fuga hacia ms = +1 y el intercambio (flip-flop) entre NV.
  3. Decoherencia: desfase puro independiente en cada qubit con factor exp(-t/T2) (cota conservadora; con
     desacople dinamico la caida es mas lenta).
  4. Diafonia de pulsos de un qubit: excitacion fuera de resonancia Omega^2/(Omega^2 + Delta_f^2).
Casos: par vertical alineado (con y sin desintonia), par vertical mixto a 2, 3 y 5 mT, par molecular con J como el
medido (55 kHz, Yamamoto 2013), y una prueba frente al par medido por Neumann et al. (2010): 9.8 nm, 42 kHz.
Resultados clave (ver CSV/JSON):
  - NV identicos (alineados, Delta = 0): el intercambio domina y la compuerta NO es CZ (F = 0.40).
    Hace falta una desintonia de ~1 MHz o mas entre las transiciones (etiquetas hiperfinas con espin nuclear
    inicializado); con la peor combinacion 14N/15N (0.645 MHz) F = 0.95.
  - Par mixto: J efectivo 69 / 63 / 50 kHz a 2 / 3 / 5 mT (el campo transversal reduce el factor 0.667 secular);
    F_CZ ~ 0.99 con T2 = 0.65 ms. Campo recomendado 2-3 mT.
Seed fija no requerida (calculo determinista). MODEL.
"""
import csv, json, math, pathlib
import numpy as np
from scipy.linalg import expm

D, GAMMA, D0 = 2870.0, 28.025, 52.07  # MHz, MHz/mT, MHz nm^3
AX = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)
s2 = 1 / math.sqrt(2)
SX = np.array([[0, s2, 0], [s2, 0, s2], [0, s2, 0]], complex)
SY = np.array([[0, -1j * s2, 0], [1j * s2, 0, -1j * s2], [0, 1j * s2, 0]], complex)
SZ = np.diag([1, 0, -1]).astype(complex)
S = [SX, SY, SZ]
I3 = np.eye(3)

def proyeccion(n):
    return sum(n[k] * S[k] for k in range(3))

def h_nv(n, B_mT, a=0.0):
    nS = proyeccion(n); b = B_mT * AX[0]
    return D * nS @ nS + GAMMA * sum(b[k] * S[k] for k in range(3)) + a * nS

def h_dip(r_nm, rhat):
    J0 = D0 / r_nm ** 3
    t = sum(np.kron(S[k], S[k]) for k in range(3))
    a = sum(rhat[k] * S[k] for k in range(3))
    return J0 * (t - 3 * np.kron(a, a))

def qubit_estados(h):
    e, v = np.linalg.eigh(h)
    return v[:, :2]  # dos niveles mas bajos (ms = 0 y ms = -1 vestidos)

def analizar(n1, n2, r_nm, rhat, B_mT=3.0, delta_MHz=0.0, T2_ms=(0.1, 0.65, 1.8)):
    h1, h2 = h_nv(n1, B_mT, +delta_MHz / 2), h_nv(n2, B_mT, -delta_MHz / 2)
    H = np.kron(h1, I3) + np.kron(I3, h2) + h_dip(r_nm, rhat)
    q1, q2 = qubit_estados(h1), qubit_estados(h2)
    P = np.column_stack([np.kron(q1[:, a], q2[:, b]) for a in range(2) for b in range(2)])  # 9 x 4
    E, V = np.linalg.eigh(H)
    idx = [int(np.argmax(np.abs(V.conj().T @ P[:, k]) ** 2)) for k in range(4)]
    Ec = E[idx]
    Jzz_MHz = Ec[0] + Ec[3] - Ec[1] - Ec[2]
    t_us = 1 / (2 * abs(Jzz_MHz))
    U = expm(-2j * math.pi * H * t_us)
    M = P.conj().T @ U @ P
    ph = np.angle(np.diag(M))
    ideal = np.diag(np.exp(1j * np.array([ph[0], ph[1], ph[2], ph[1] + ph[2] - ph[0] + math.pi])))
    d = 4
    F_coh = float((abs(np.trace(ideal.conj().T @ M)) ** 2 + np.trace(M.conj().T @ M).real) / (d * (d + 1)))
    fuga = float(1 - np.trace(M.conj().T @ M).real / d)
    out = {'J_zz_kHz': round(abs(Jzz_MHz) * 1e3, 2), 'tCZ_us': round(t_us, 3), 'F_coherente': round(F_coh, 6), 'fuga': f'{fuga:.1e}'}
    for T2 in T2_ms:
        c = math.exp(-t_us / (T2 * 1e3))
        F_pro_deph = ((1 + c) / 2) ** 2
        F_deph = (d * F_pro_deph + 1) / (d + 1)
        out[f'F_CZ_T2_{T2}ms'] = round(F_coh * F_deph, 4)
    return out

def diafonia(B_mT, Omega_MHz):
    """Excitacion fuera de resonancia de la otra clase en un pulso pi selectivo (cota de Rabi)."""
    def lineas(th):
        h = D * SZ @ SZ + GAMMA * B_mT * (math.cos(th) * SZ + math.sin(th) * SX)
        e = np.sort(np.linalg.eigvalsh(h).real); return e[1] - e[0], e[2] - e[0]
    sep = min(abs(p - q) for p in lineas(0) for q in lineas(math.acos(-1 / 3)))
    return round(sep, 1), Omega_MHz ** 2 / (Omega_MHz ** 2 + sep ** 2)

if __name__ == "__main__":
    z = AX[0]; filas = []
    mol = (AX[0] + AX[2]) / np.linalg.norm(AX[0] + AX[2])
    casos = [
        ('alineado 7.5 nm, B 3 mT, Delta 0 (NV identicos)', AX[0], AX[0], 7.5, z, 0.0, 3.0),
        ('alineado 7.5 nm, B 3 mT, Delta 0.645 MHz (peor combinacion 14N/15N)', AX[0], AX[0], 7.5, z, 0.645, 3.0),
        ('alineado 7.5 nm, B 3 mT, Delta 1.515 MHz', AX[0], AX[0], 7.5, z, 1.515, 3.0),
        ('mixto 7.5 nm, B 2 mT', AX[0], AX[1], 7.5, z, 0.0, 2.0),
        ('mixto 7.5 nm, B 3 mT', AX[0], AX[1], 7.5, z, 0.0, 3.0),
        ('mixto 7.5 nm, B 5 mT', AX[0], AX[1], 7.5, z, 0.0, 5.0),
        ('molecular, ejes distintos, 10.9 nm (J como el par medido de 55 kHz)', AX[0], AX[2], 10.9, mol, 0.0, 3.0),
    ]
    for nombre, n1, n2, r, rh, dlt, B in casos:
        res = analizar(n1, n2, r, np.asarray(rh, float), B_mT=B, delta_MHz=dlt)
        res = {'caso': nombre, **{k: (float(v) if isinstance(v, np.floating) else v) for k, v in res.items()}}
        filas.append(res); print(res)
    # Prueba frente a una medicion: Neumann et al. 2010, par a 9.8 +- 0.3 nm con acoplamiento de 42 kHz.
    J0 = D0 / 9.8 ** 3 * 1e3
    factor = 42.0 / J0
    neumann = {'J0_kHz_a_9.8nm': round(J0, 1), 'factor_angular_requerido': round(factor, 2),
               'rango_permitido': '0 a 2', 'consistente': bool(0 <= factor <= 2)}
    print('Neumann 2010:', neumann)
    cross = {f'B={B} mT, Omega={Om} MHz': {'separacion_MHz': diafonia(B, Om)[0], 'error_diafonia': f'{diafonia(B, Om)[1]:.1e}'}
             for B in (2, 3, 5) for Om in (1, 2, 5)}
    for k, v in cross.items(): print(k, v)
    out = pathlib.Path(__file__).with_suffix('.csv')
    with out.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
    pathlib.Path(__file__).with_suffix('.json').write_text(json.dumps({'compuerta': filas, 'neumann_2010': neumann, 'diafonia': cross}, indent=1, ensure_ascii=False))
