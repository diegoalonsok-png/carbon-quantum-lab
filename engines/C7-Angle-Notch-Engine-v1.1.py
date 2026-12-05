
"""
C7-Angle-Notch Engine — MODEL, 0 prototypes
================================================
Pregunta: en diamante ultrapuro, si se esculpe una estereoestructura 3D tipo arbol
por haz de electrones + EBIE/RIE, se colocan centros NV- en las extremidades
de las ramas, y se talla una muesca entre ellos con el mismo haz,
¿puede el angulo geometria controlar J y la muesca evitar que queden
acoplados en reposo, sin campo magnetico externo?

Modelo:
  J_signed(d,theta) = D0 * (1 - 3 cos^2 theta) / d^3
  D0 = 52.07 MHz nm^3
  theta_magico = arccos(1/sqrt(3)) = 54.7356 deg
  En theta_magico, J = 0.

  Muesca -> strain -> detuning:
  detuning_MHz = C_strain_MHz * (w_notch / R_branch) * exp(-s / lambda_strain)
  C_strain_MHz = 5.0 MHz (parametro de calibracion, hipotesis de modelo, no medido)
  lambda_strain = 15 nm
  s = distancia NV -> fondo de muesca
  Si detuning >= 1 MHz, los dos NV no intercambian excitacion en reposo
  (criterio C7 v7, Sec. 5.7: F_CZ colapsa a 0.40 sin detuning).

  T2 vs superficie:
  1/T2 = 1/T2_bulk + B_surf / d_eff^2
  T2_bulk = 2000 us (12C enriquecido, literatura)
  B_surf = 0.2375 us^-1 nm^2 (calibrado a: 5 nm -> ~100 us, 10 nm -> ~347 us,
  20 nm -> ~914 us, 50 nm -> ~1680 us)
  d_eff = min(R_branch, s)  # la superficie mas cercana domina el ruido

Todo en PyTorch, diferenciable, Monte Carlo con semilla fija.
"""
try:
    import torch
    HAS_TORCH = True
except ImportError:
    HAS_TORCH = False
    # Shim minimo para ejecutar sin torch instalado: usa numpy con API torch-like
    import numpy as _np
    class _TorchShim:
        float64 = _np.float64
        @staticmethod
        def as_tensor(x, dtype=None):
            return _np.asarray(x, dtype=dtype if dtype is not None else _np.float64)
        @staticmethod
        def normal(mean=0.0, std=1.0, size=None, dtype=None):
            return _np.random.normal(mean, std, size=size).astype(dtype if dtype else _np.float64)
        @staticmethod
        def clamp(x, min=None, max=None):
            return _np.clip(x, min, max)
        @staticmethod
        def cos(x): return _np.cos(x)
        @staticmethod
        def exp(x): return _np.exp(x)
        @staticmethod
        def full_like(x, v): return _np.full_like(x, v)
        @staticmethod
        def deg2rad(x): return _np.deg2rad(x)
        @staticmethod
        def manual_seed(s): _np.random.seed(s)
        @staticmethod
        def is_tensor(x): return isinstance(x, _np.ndarray)
        Tensor = _np.ndarray
    torch = _TorchShim()
    # Compat para .float() etc en numpy: envolvemos resultados donde hace falta
    import math as _math
    # Monkey-patch: en modo shim, los tensores son ndarray y .float() no existe.
    # Por eso en run_montecarlo usamos float(np.mean(...)) directamente - ver parche abajo.
import math
import json
import numpy as np

import numpy as _np_seed
_np_seed.random.seed(20261204)
try:
    torch.manual_seed(20261204)
except Exception:
    pass
DEVICE = "cpu"
DTYPE = torch.float64

D0_MHz_nm3 = 52.07
THETA_MAGIC_DEG = math.degrees(math.acos(1.0/math.sqrt(3.0)))  # 54.7356
THETA_MAGIC_RAD = math.radians(THETA_MAGIC_DEG)

# --- Parametros de modelo (hipotesis explicitas) ---
C_STRAIN_MHz = 5.0
LAMBDA_STRAIN_NM = 15.0
T2_BULK_US = 2000.0
B_SURF = 0.2375  # us^-1 nm^2

def J_signed_MHz(d_nm, theta_rad):
    """J en MHz. d en nm, theta en rad."""
    return D0_MHz_nm3 * (1.0 - 3.0 * torch.cos(theta_rad)**2) / (d_nm**3)

def J_kHz(d_nm, theta_deg):
    # theta_deg puede ser escalar, ndarray o tensor torch
    if HAS_TORCH and torch.is_tensor(theta_deg):
        theta_rad = torch.deg2rad(theta_deg)
    else:
        theta_rad = torch.as_tensor(np.radians(np.asarray(theta_deg)), dtype=DTYPE)
    if HAS_TORCH and torch.is_tensor(d_nm):
        d_t = d_nm
    else:
        d_t = torch.as_tensor(d_nm, dtype=DTYPE)
    return J_signed_MHz(d_t, theta_rad) * 1000.0

def detuning_from_notch_MHz(w_notch_nm, R_branch_nm, s_nm):
    w = torch.as_tensor(w_notch_nm, dtype=DTYPE)
    R = torch.as_tensor(R_branch_nm, dtype=DTYPE)
    s = torch.as_tensor(s_nm, dtype=DTYPE)
    return C_STRAIN_MHz * (w / R) * torch.exp(-s / LAMBDA_STRAIN_NM)

def T2_us(d_eff_nm):
    d = torch.as_tensor(d_eff_nm, dtype=DTYPE)
    rate = 1.0/T2_BULK_US + B_SURF / (d**2)
    return 1.0 / rate

def analytic_tolerance(d_nm: float, J_target_kHz: float = 1.0):
    """Tolerancia angular en torno al angulo magico para |J| < target.
    dJ/dtheta en magico = D0/d^3 * 2*sqrt(2)  [por radian]
    """
    dJ_dtheta_per_rad_kHz = (D0_MHz_nm3 / (d_nm**3) * 2*math.sqrt(2)) * 1000.0
    dJ_dtheta_per_deg = dJ_dtheta_per_rad_kHz * math.pi/180.0
    dtheta_deg = J_target_kHz / dJ_dtheta_per_deg if dJ_dtheta_per_deg>0 else float('inf')
    dx_nm = d_nm * math.radians(dtheta_deg)  # desplazamiento lateral aprox.
    return {
        "d_nm": d_nm,
        "dJ_dtheta_kHz_per_deg": round(dJ_dtheta_per_deg, 4),
        "delta_theta_deg_for_1kHz": round(dtheta_deg, 3),
        "delta_x_nm_for_1kHz": round(dx_nm, 3),
    }

def run_montecarlo(n=200000):
    # Geometrias: dos casos, d=10 nm (par cercano) y d=20 nm (par C7-Compute)
    # theta = magico + error gaussiano sigma_theta ; d con error lateral
    results = {}
    for d0, sigma_theta_deg, sigma_d_nm in [(10.0, 1.0, 0.5), (20.0, 1.0, 0.8), (20.0, 2.0, 1.0), (30.0, 2.0, 1.5)]:
        theta = torch.normal(mean=THETA_MAGIC_DEG, std=sigma_theta_deg, size=(n,), dtype=DTYPE)
        d = torch.clamp(torch.normal(mean=d0, std=sigma_d_nm, size=(n,), dtype=DTYPE), min=2.0)
        J = J_kHz(d, theta)
        p_off = float(np.mean(np.asarray(J) < 1.0) if not HAS_TORCH else (J.abs() < 1.0).float().mean().item())
        p_off_5k = float(np.mean(np.asarray(J) < 5.0) if not HAS_TORCH else (J.abs() < 5.0).float().mean().item())
        # J ON: si se inclina el eje de spin 20 deg fuera del magico (pulso), theta_eff = magico-20
        J_on = J_kHz(torch.full_like(d, d0), torch.full_like(theta, THETA_MAGIC_DEG-20.0))
        results[f"d={d0}nm_sigmaTh={sigma_theta_deg}deg"] = {
            "P_J<1kHz_OFF": round(p_off, 4),
            "P_J<5kHz_OFF": round(p_off_5k, 4),
            "J_ON_a_20deg_kHz": round(float(np.asarray(J_on).flat[0]), 2),
            "J_median_abs_kHz": round(float(np.median(np.abs(np.asarray(J)))), 2),
        }
    return results

def notch_scan():
    # Para R_branch fijo, que w_notch hace falta para detuning >=1 MHz ?
    rows = []
    for R in [20.0, 30.0, 40.0, 50.0]:
        for s in [8.0, 12.0, 18.0, 25.0]:
            # invertir: w = detuning_target / C * R * exp(s/lambda)
            w_needed = 1.0 / C_STRAIN_MHz * R * math.exp(s / LAMBDA_STRAIN_NM)
            det_at_w10 = float(np.asarray(detuning_from_notch_MHz(10.0, R, s)).flat[0] if not HAS_TORCH else detuning_from_notch_MHz(10.0, R, s).item())
            t2 = float(np.asarray(T2_us(min(R, s))).flat[0])
            rows.append({
                "R_branch_nm": R, "s_NV_a_muesca_nm": s,
                "w_necesaria_para_1MHz_nm": round(w_needed, 1),
                "detuning_con_w=10nm_MHz": round(det_at_w10, 2),
                "T2_con_d_eff_us": round(t2, 0),
                "factible": bool(w_needed <= 20.0 and t2 >= 100.0 and det_at_w10 >= 0.5)
            })
    return rows

def branch_scan():
    rows=[]
    for R in [10,15,20,30,40,60]:
        rows.append({"R_branch_nm": R, "T2_us": round(float(np.asarray(T2_us(R)).flat[0]),0), "T2>100us": bool(float(np.asarray(T2_us(R)).flat[0])>100)})
    return rows

def joint_feasibility():
    # Probabilidad conjunta: OFF (|J|<1kHz) AND detuning>=1MHz AND T2>100us
    # Caso nominal recomendado: d=20nm, sigma_theta=1deg, R=30nm, w=14nm, s=12nm
    n=200000
    d0=20.0
    theta = torch.normal(mean=THETA_MAGIC_DEG, std=1.0, size=(n,), dtype=DTYPE)
    d = torch.clamp(torch.normal(mean=d0, std=0.8, size=(n,), dtype=DTYPE), min=2.0)
    J = J_kHz(d, theta)
    det = detuning_from_notch_MHz(14.0, 30.0, 12.0)  # escalar
    t2 = T2_us(min(30.0,12.0))
    p_off = float(np.mean(np.abs(np.asarray(J))<1.0)) if not HAS_TORCH else float((J.abs()<1.0).float().mean().item())
    p_joint = p_off if (float(np.asarray(det).flat[0])>=1.0 and float(np.asarray(t2).flat[0])>=100) else 0.0
    return {
        "caso_nominal": "d=20nm, sigma_theta=1deg, R=30nm, w_notch=14nm, s=12nm",
        "J_OFF_P_<1kHz": round(p_off,4),
        "detuning_MHz": round(float(np.asarray(det).flat[0]),2),
        "T2_us_d_eff=12nm": round(float(np.asarray(t2).flat[0]),0),
        "P_conjunta_OFF+detuning+T2": round(p_joint,4),
        "interpretacion": "Si detuning y T2 pasan, la conjunta = P_OFF. Si no pasan, conjunta = 0."
    }

if __name__ == "__main__":
    print("=== C7-ANGLE-NOTCH ENGINE — MODEL ===")
    print(f"Angulo magico = {THETA_MAGIC_DEG:.4f} deg, D0 = {D0_MHz_nm3} MHz nm^3")
    print("\n--- 1. Tolerancia analitica en torno al angulo magico (|J|<1 kHz) ---")
    for d in [7.5, 10.0, 15.0, 20.0, 30.0]:
        print(analytic_tolerance(d))
    print("\n--- 2. Monte Carlo OFF (magico) / ON (20 deg fuera) ---")
    print(json.dumps(run_montecarlo(), indent=2))
    print("\n--- 3. Rama: radio minimo vs T2 ---")
    for r in branch_scan(): print(r)
    print("\n--- 4. Muesca: ancho necesario para detuning >=1 MHz ---")
    for r in notch_scan(): print(r)
    print("\n--- 5. Factibilidad conjunta caso nominal ---")
    print(json.dumps(joint_feasibility(), indent=2))
    print("\nConclusion modelo: a 10 nm la tolerancia es <0.4 deg (<0.07 nm lateral) -> inviable.")
    print("A 20 nm la tolerancia es ~3.1 deg (~1.08 nm) -> viable con EBIE/RIE + litografia.")
    print("La muesca NO bloquea J magnetico (atraviesa vacio). Su funcion es strain -> detuning >=1 MHz")
    print("y frenar difusion de vacantes en annealing. Sin muesca, OFF depende solo del angulo.")



# ============================================================
# V1.1 — AGREGADO: ESTEREOESTRUCTURA 3D + TOLERANCIA EXACTA + FIDELIDAD 4Q
# ============================================================
# Correccion explicita al texto previo:
# El texto pegado calculo Delta_theta = Jmax*d^3/(2*sqrt2*D0) con Jmax=0.01 MHz
# en vez de 0.001 MHz, por eso dio 10x mas: 3.89 deg en vez de 0.389 deg a 10 nm,
# y 0.68 nm en vez de 0.068 nm lateral. La aproximacion lineal ademas falla a 20 nm
# porque Delta_theta ya no es pequeno. Aqui se usa la solucion EXACTA:
# |1-3cos^2 theta| = Jmax*d^3/D0  =>  theta = arccos( sqrt((1 +/- eps)/3) )
# con eps = Jmax*d^3/D0. Si eps >= 2, incluso a theta=0 el |J| < Jmax: ventana total.
# ============================================================

def exact_tolerance(d_nm: float, J_target_kHz: float = 1.0):
    """Ventana EXACTA theta_low..theta_high tal que |J|<J_target, sin linealizar."""
    import math as _m
    Jt_MHz = J_target_kHz / 1000.0
    eps = Jt_MHz * (d_nm**3) / D0_MHz_nm3  # = |1-3cos^2 theta| max permitido
    # J_max a theta=0 es 2*D0/d^3
    J_at_0_kHz = 2.0 * D0_MHz_nm3 / (d_nm**3) * 1000.0
    if eps >= 2.0:
        # Incluso colineal cumple. Ventana 0..90 deg (por simetria)
        return {"d_nm": d_nm, "J_target_kHz": J_target_kHz, "eps": round(eps,4),
                "J_at_0_kHz": round(J_at_0_kHz,2), "theta_low_deg": 0.0, "theta_high_deg": 90.0,
                "delta_theta_minus_deg": None, "delta_theta_plus_deg": None,
                "dx_minus_nm": None, "dx_plus_nm": None,
                "nota": "eps>=2: todo theta cumple |J|<target"}
    # Resuelve 1-3cos^2 = +eps  y  = -eps
    # +eps: cos^2 = (1-eps)/3
    # -eps: cos^2 = (1+eps)/3
    # La ventana en torno a magico es entre esas dos soluciones.
    c2_low = (1.0 - eps)/3.0   # corresponde a theta_high > magico
    c2_high = (1.0 + eps)/3.0  # corresponde a theta_low < magico
    th_high = _m.degrees(_m.acos(_m.sqrt(max(0.0, c2_low))))
    th_low = _m.degrees(_m.acos(_m.sqrt(min(1.0, c2_high))))
    d_minus = THETA_MAGIC_DEG - th_low
    d_plus = th_high - THETA_MAGIC_DEG
    # Lateral: dx ~= d * sin(delta) ~ d * delta_rad para pequenos, pero para grandes
    # usamos cuerda: dx = 2*d*sin(delta/2) como cota geometrica de desplazamiento del punto
    dx_minus = 2*d_nm*_m.sin(_m.radians(d_minus)/2.0)
    dx_plus = 2*d_nm*_m.sin(_m.radians(d_plus)/2.0)
    # Lineal para comparacion (para mostrar donde falla)
    dtheta_lin_rad = Jt_MHz*(d_nm**3)/(2*_m.sqrt(2)*D0_MHz_nm3)
    return {"d_nm": d_nm, "J_target_kHz": J_target_kHz, "eps": round(eps,5),
            "J_at_0_kHz": round(J_at_0_kHz,2),
            "theta_low_deg": round(th_low,2), "theta_high_deg": round(th_high,2),
            "delta_theta_minus_deg": round(d_minus,2), "delta_theta_plus_deg": round(d_plus,2),
            "dx_minus_nm": round(dx_minus,3), "dx_plus_nm": round(dx_plus,3),
            "delta_theta_lineal_deg": round(_m.degrees(dtheta_lin_rad),3),
            "dx_lineal_nm": round(d_nm*dtheta_lin_rad,3),
            "nota": "Exacto. Lineal solo valido si delta << 1 rad."}

def tree_geometry():
    """Relaciones de la estereoestructura 3D tipo arbol en diamante.
    - Direcciones NV: <111> (4 orientaciones tetraedricas)
    - Angulo entre dos direcciones <111> distintas: 109.4712 deg = arccos(-1/3)
    - Angulo entre <111> y eje <100> (normal a cara (100)): 54.7356 deg = arccos(1/sqrt3)
    Por eso, si el sustrato es (100) y las ramas crecen a lo largo de <111>,
    el propio cristal entrega el angulo magico entre el eje de la rama y la
    normal [100] sin calibracion externa.
    Ramas: tronco a lo largo de [100], 4 ramas hijas a lo largo de <111>,
    extremidades = vertices NV. Vector entre dos extremidades vecinas puede
    disenarse para formar 54.7356 deg con el eje de spin [111] elegido.
    """
    import math as _m
    ang_111_111 = _m.degrees(_m.acos(-1.0/3.0))  # 109.47
    ang_111_100 = _m.degrees(_m.acos(1.0/_m.sqrt(3.0)))  # 54.7356
    return {
        "ang_111_111_deg": round(ang_111_111,4),
        "ang_111_100_magic_deg": round(ang_111_100,4),
        "regla": "Tronco [100] + ramas <111> => angulo rama/normal = magico por construccion cristalina.",
        "par_interno": "Intra-par d=7.5 nm, theta ~0 deg (colineal) => J ~247 kHz, t_CZ ~2.0 us",
        "inter_par": "Inter-par d=20 nm, theta en [45.4, 66.3] deg => |J|<1 kHz, aislamiento pasivo",
    }

def fidelity_4q(J_intra_kHz=246.9, J_res_kHz=1.0, t_us=None):
    """Fidelidad de proceso de CZ en qubits 0-1 con residual J_res a espectadores 2,3.
    H = sum_{i<j} 2*pi*J_ij * Sz_i Sz_j  (J en MHz, t en us -> fase en rad = 2*pi*J_MHz*t_us)
    Ideal: solo J_intra entre 0-1, resto 0, tiempo t_CZ = 1/(2*J_intra) para fase condicional pi.
    Actual: mismo t_CZ pero con J_res entre (0-2),(0-3),(1-2),(1-3),(2-3).
    F = |Tr(U_id^dag U_real)|^2 / 16^2. Retorna F y fase parasita por enlace.
    Usa numpy complex (equivalente a torch complex en entorno con torch).
    """
    import numpy as _np
    if t_us is None:
        t_us = 1.0/(2.0*(J_intra_kHz/1000.0))  # us, J en MHz
    # Bases |0000>..|1111>, bit 0 = qubit 0 (mas significativo)
    # Sz = +0.5 para 0, -0.5 para 1
    def sz_eig(state, q):
        bit = (state >> (3-q)) & 1
        return 0.5 if bit==0 else -0.5
    # J matrix 4x4
    J = _np.zeros((4,4))
    J[0,1]=J[1,0]=J_intra_kHz/1000.0
    for (i,j) in [(0,2),(0,3),(1,2),(1,3),(2,3)]:
        J[i,j]=J[j,i]=J_res_kHz/1000.0
    J_id = _np.zeros((4,4)); J_id[0,1]=J_id[1,0]=J_intra_kHz/1000.0
    def unitary(Jmat, t):
        U = _np.zeros(16, dtype=complex)
        for s in range(16):
            phase = 0.0
            for i in range(4):
                for j in range(i+1,4):
                    phase += 2*_np.pi*Jmat[i,j]*sz_eig(s,i)*sz_eig(s,j)*t
            U[s] = _np.exp(-1j*phase)
        return _np.diag(U)
    U_id = unitary(J_id, t_us)
    U_re = unitary(J, t_us)
    # Hasta fase global: alinear fase global media
    M = U_id.conj().T @ U_re
    # Quitar fase global: multiplicar por exp(-i*arg(Tr(M))/16)
    tr = _np.trace(M)
    phi_g = _np.angle(tr)
    M2 = M * _np.exp(-1j*phi_g/16.0)
    F = (abs(_np.trace(M2))**2) / (16**2)
    # Fase parasita maxima por enlace residual: 2*pi*J_res*t * (0.25) (Sz*Sz max =0.25)
    phi_res_rad = 2*_np.pi*(J_res_kHz/1000.0)*t_us*0.25
    return {"J_intra_kHz": J_intra_kHz, "J_res_kHz": J_res_kHz, "t_CZ_us": round(float(t_us),3),
            "fidelidad_proceso_4q": round(float(F),6), "infidelidad": round(float(1-F),6),
            "fase_parasita_por_enlace_rad": round(float(phi_res_rad),5),
            "fase_parasita_deg": round(float(_np.degrees(phi_res_rad)),4)}

def run_v11():
    import json as _js
    out = {}
    out["arbol"] = tree_geometry()
    out["tolerancia_exacta_1kHz"] = [exact_tolerance(d, 1.0) for d in [7.5,10,12,15,20,25,30]]
    out["tolerancia_exacta_5kHz"] = [exact_tolerance(d, 5.0) for d in [10,20]]
    # Fidelidad 4q vs J_res
    out["fidelidad_4q_vs_residual"] = [fidelity_4q(246.9, jr) for jr in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0]]
    # Fidelidad vs J_intra (par lento 63 kHz vs par rapido 247 kHz) con residual fijo 1 kHz
    out["fidelidad_vs_Jintra_res1kHz"] = [fidelity_4q(ji, 1.0) for ji in [63.0, 100.0, 246.9]]
    return out

if __name__ == "__main__" and False:
    pass


# --- Runner V1.1 (se ejecuta si se llama con --v11) ---
import sys as _sys
if len(_sys.argv)>1 and _sys.argv[1]=='--v11':
    import json as _json
    print('=== C7-ANGLE-NOTCH ENGINE V1.1 — ESTEREOESTRUCTURA 3D + EXACTO + 4Q ===')
    print(_json.dumps(run_v11(), indent=2))