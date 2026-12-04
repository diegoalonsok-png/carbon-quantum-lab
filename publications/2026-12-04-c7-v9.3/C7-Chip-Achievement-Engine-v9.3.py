# C7 - Motor de Logro del Chip - Adaptado de motores v6/v7/v8 + P0
# Diego A. Kurilo - Carbon Quantum Lab - C7 v9.3 - 4 Dec 2026 - Incluye modulo de falla
# v9.3 (correccion sobre v9.1): steering con 15N2+ (30 amu, carga +1e) en lugar de 28 amu / 2e;
#   P(>=64) exacto (Poisson) junto a la aproximacion normal; P(falla J) exacta desde el straggle.
# Supuestos declarados: P0 asume P(NV-) = 0.5 sin gate (nivel de Fermi en la transicion de carga);
#   con iluminacion laser NV- suele quedar cerca de 0.7 por fotoionizacion. En motor_falla, P0 es el
#   riesgo binario de que la tecnologia de gate funcione (no una fraccion por sitio): P_usable (Modelo A)
#   ya incluye un filtro de carga, por lo que no debe leerse como doble conteo por sitio.
# MODEL: todo es calculo, no MEDIDO. 0 prototipos.
# Testea: J, angulo, carga, polarizacion, yield, tiempo, logro del chip

import math

D0 = 52.07  # MHz*nm^3 - constante dipolar NV-NV
D_GS = 2.87 # GHz - zero-field splitting
GAMMA = 28.0 # GHz/T - giromagnetico
K_B = 1.380649e-23
T_ROOM = 300.0

# ---------- MOTOR 1: ACOPLE J(d, theta) ----------
def motor_J(d_nm, theta_deg):
    """J_signed = D0*(1-3cos^2 theta)/d^3, devuelve kHz"""
    theta = math.radians(theta_deg)
    J_MHz = D0 * (1 - 3*math.cos(theta)**2) / (d_nm**3)
    return J_MHz * 1000  # kHz

def motor_t_ent(J_kHz):
    return 1/(2*abs(J_kHz)*1000) * 1e6  # us

def motor_T2_J(T2_us, J_kHz):
    return T2_us * J_kHz / 1000  # T2 * J (adimensional, >1 = entrelaza antes de decoherer)

# ---------- MOTOR 2: ANGULO ----------
def motor_angulo():
    # Tetraedrico
    a_111_100 = math.degrees(math.acos(1/math.sqrt(3)))  # 54.7356
    a_111_111 = math.degrees(math.acos(-1/3))  # 109.47
    proj_misaligned = -1/3
    P_aligned_1 = 0.25
    P_ge1_aligned = 1 - (0.75**2)  # 0.4375 para par
    return a_111_100, a_111_111, proj_misaligned, P_ge1_aligned

# ---------- MOTOR 3: CARGA NV- ----------
def motor_carga(k_rec, k_ion):
    # P(NV-) = k_rec / (k_rec + k_ion)
    P = k_rec / (k_rec + k_ion)
    # ratio necesario para 97%
    ratio_needed = 0.97/0.03
    return P, ratio_needed

# ---------- MOTOR 4: POLARIZACION VERTICE P0 ----------
def motor_polarizacion(E_V_per_um, dipolo_nm=0.1):
    # Stark ground: ~0.5 kHz por V/um
    stark_kHz = 0.5 * E_V_per_um
    # Energia polarizacion: U = p*E, p = q*d
    q = 1.602e-19
    p = q * dipolo_nm*1e-9
    E_SI = E_V_per_um * 1e6  # V/m (1 V/um = 1e6 V/m)
    U_J = p * E_SI
    U_eV = U_J / q
    U_kT = U_J / (K_B * T_ROOM)
    return stark_kHz, U_eV, U_kT

def motor_steering(desplazamiento_nm=40, gap_mm=1.0, E_keV=5, masa_amu=30.0, carga_e=1):
    # v9.3: 15N2+ = 30 amu, carga +1e (dos atomos, una sola carga). v9.1 usaba 28 amu y 2e (error x2).
    m = masa_amu*1.66053907e-27
    q = carga_e*1.602176634e-19
    Ekin = E_keV*1000*1.602176634e-19
    v = math.sqrt(2*Ekin/m)
    t = gap_mm*1e-3 / v
    # desplazamiento d = (1/2)(qE/m) t^2  ->  E = 2*d*m / (q*t^2)
    d = desplazamiento_nm*1e-9
    E_needed = 2*d*m / (q * t*t)
    return v, t*1e9, E_needed

# ---------- MOTOR 5: YIELD / LOGRO ----------
def motor_yield(Pz=1.0, Pxy=0.05, Porient=0.4375, Pcharge=0.65):
    # P_pair = Pz * Pxy * Porient * Pcharge -> en v8 ~0.014 con ajustes
    # Aqui usamos valores base y luego calibrado v8
    P_pair_raw = Pz * Pxy * Porient * Pcharge
    # Calibrado v8: P_pair = 0.014, P_usable = 0.0081
    P_pair_v8 = 0.014
    P_usable_v8 = 0.0081
    return P_pair_raw, P_pair_v8, P_usable_v8

def motor_logro(N_sitios, P_usable=0.0081):
    # Prob de >=1 par usable, >=1 par, esperado
    P_0 = (1-P_usable)**N_sitios
    P_ge1 = 1 - P_0
    esperado = N_sitios * P_usable
    return P_ge1, esperado

def poisson_ge(k, lam):
    """P(X >= k) exacta para Poisson(lam)."""
    term = math.exp(-lam); s = 0.0
    for i in range(k):
        s += term; term *= lam/(i+1)
    return 1 - s

def motor_falla_J(FWHM_nm, d0_nm=7.5, d_max_nm=13.23):
    """P(d > d_max) con sigma_d = sqrt(2)*FWHM/2.355 (exacta, normal)."""
    sd = math.sqrt(2)*FWHM_nm/2.355
    return 0.5*(1 - math.erf((d_max_nm - d0_nm)/(sd*math.sqrt(2))))

def motor_64(N_sitios=7901, P_usable=0.0081):
    esperado = N_sitios * P_usable
    # Prob de >=64 pares (Poisson aprox)
    # Usamos aproximacion normal para Poisson lambda=esperado
    import math
    lam = esperado
    # P(X>=64) ~ 1 - Phi((63.5-lam)/sqrt(lam))
    z = (63.5 - lam)/math.sqrt(lam)
    # erf
    Phi = 0.5*(1+math.erf(z/math.sqrt(2)))
    return lam, 1-Phi

# ---------- RUN TEST ----------
if __name__ == "__main__":
    print("=== C7 MOTOR DE LOGRO DEL CHIP - TEST MATEMATICA ===")
    print("")
    # J
    for d, th in [(7.5,0),(7.5,54.7356),(13.23,0),(10,0)]:
        J = motor_J(d, th)
        print(f"J(d={d}nm, theta={th:.2f}deg) = {J:.1f} kHz | t_ent={motor_t_ent(J):.2f} us | T2*J={motor_T2_J(100, J):.1f} (T2=100us)")
    print("")
    a1,a2,proj,Pge = motor_angulo()
    print(f"Angulo [111] vs [100] = {a1:.4f} deg | [111] vs [1-11] = {a2:.2f} deg | proj misaligned = {proj:.3f} | P(>=1 aligned en par) = {Pge:.4f}")
    print("")
    for krec,kion in [(32.3,1),(10,1),(1,1)]:
        P, need = motor_carga(krec,kion)
        print(f"Carga k_rec/k_ion={krec}/{kion} -> P(NV-)={P:.3f} | ratio necesario para 97% = {need:.1f}")
    print("")
    for E in [1,10,100]:
        stark,Uev,UkT = motor_polarizacion(E)
        print(f"Polarizacion E={E} V/um -> Stark ~{stark:.1f} kHz | U={Uev:.4f} eV = {UkT:.3f} kT -> {'NO atrapa solo, necesita pozo 1-2 eV' if UkT<1 else 'atrapa'}")
    v,t,Eneed = motor_steering()
    print(f"Steering 15N2+ (30 amu, +1e) 5keV: v={v/1000:.1f} km/s, t gap 1mm={t:.1f} ns, E para 40nm={Eneed:.0f} V/m")
    print("")
    Praw, Ppair, Pusable = motor_yield()
    print(f"Yield: P_pair crudo={Praw:.4f} | P_pair v8 calibrado={Ppair} | P_usable={Pusable}")
    for N in [164, 1000, 7901]:
        Pge1, esp = motor_logro(N, Pusable)
        print(f"  N={N} sitios -> P(>=1 usable)={Pge1:.4f} | esperado={esp:.1f} pares")
    lam, P64 = motor_64()
    print(f"C7-64: N=7901 -> esperado={lam:.1f} pares | P(>=64)={P64:.3f} (normal) | {poisson_ge(64, lam):.3f} (Poisson exacto)")
    print(f"P(falla J): FWHM 1.6 nm = {motor_falla_J(1.6):.2e} | FWHM 3.55 nm = {motor_falla_J(3.55):.4f}")
    print("")
    print("VEREDICTO CALCULO:")
    print("  P0: si gate lleva P(NV-) 0.5->0.97, P0 PASA. Si no, chip NO se logra.")
    print("  P1: con 164 sitios, P(>=1)=0.736 -> plausible, no garantizado.")
    print("  P3: J>=45kHz si d<=13.23nm -> con FWHM 1.6nm, P=1.0000")
    print("  LOGRO TOTAL = P0 * P1 * P2 * P3 * P4. Si uno falla, chip falla.")


# ---------- v9.1: MODULO DE FALLA ----------
def motor_falla(N_sitios=164, P_usable=0.0081, P0=0.5):
    """Devuelve dict con probabilidades de falla por etapa y total"""
    P_falla_0_usable = (1-P_usable)**N_sitios
    P_exito_ge1 = 1 - P_falla_0_usable
    # C7-64
    lam = 7901*P_usable
    z = (63.5-lam)/math.sqrt(lam)
    Phi = 0.5*(1+math.erf(z/math.sqrt(2)))
    P_falla_lt64 = Phi
    P_exito_ge64 = 1-Phi
    P_exito_total_64 = P0 * P_exito_ge64
    return {
        "N": N_sitios,
        "P_falla_0_usable": P_falla_0_usable,
        "P_exito_ge1": P_exito_ge1,
        "P_falla_lt64": P_falla_lt64,
        "P_exito_ge64": P_exito_ge64,
        "P0": P0,
        "P_falla_total_64": 1-P_exito_total_64,
        "P_exito_total_64": P_exito_total_64,
        "P_falla_por_sitio": 1-P_usable,
        "P_falla_orientacion_por_par": 0.75**2,
        "P_exito_ge64_poisson_exacto": poisson_ge(64, lam),
        "P_falla_J_16nm": motor_falla_J(1.6),
        "P_falla_J_355nm": motor_falla_J(3.55),
    }

# --- TEST v9.1 FALLA ---
if __name__ == '__main__':
    print('\n=== v9.3 TABLA DE FALLA ===')
    for N in [164,1000,7901]:
        r=motor_falla(N, P0=0.5)
        print(f"N={N}: P(falla 0 usable)={r['P_falla_0_usable']:.4f} | P(exito >=1)={r['P_exito_ge1']:.4f}")
    r=motor_falla(7901, P0=0.5)
    print(f"C7-64: P(falla <64)={r['P_falla_lt64']:.3f} | P0=0.5 -> P(falla total)={r['P_falla_total_64']:.3f}")
    print(f"Por sitio: P(falla)={r['P_falla_por_sitio']:.4f} | Orientacion por par: P(falla)={r['P_falla_orientacion_por_par']:.4f}")
