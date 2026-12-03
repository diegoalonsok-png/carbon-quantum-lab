
"""
Carbon Quantum Lab - CHIP DIAMANTE REALISTA - Modelo completo
Sintesis de todo lo conversado:
- v1.1: 0.3K, ABC grafeno, 12x12 um, 5x5 NV, Isd 14.1 nA, T2 186 us
- C4-C: grafitado, 300K, T2 84 us modelo ideal, On/Off 3.9 malo
- C5: gate capacitivo, leakage <0.3 pA
- C6: superred sp3/sp2, 12C puro, tension
- C6 v2: T2 calibrado 419 us, Rabi 42 MHz, T1 5 ms, T2* 2.1 us
- Ahora: CHIP REALISTA: 25 NV con errores reales, Monte Carlo, sin inflar

Modelo realista incluye:
- Posicion NV con error 15 nm
- Tension media 0.08% + gradiente 0.02%/um + dispersion
- Distancia NV-sp2 150 nm +/- 20 nm
- 13C residual 0.01% + fluctuacion local
- Ruido carga sp2
- Calentamiento laser: local 315K, no 300K exacto
- Inhomogeneidad MW 5%
- Contraste con dispersion optica
- Fidelidad lectura finita
- Acoplamiento dipolar 2 qubits (muestra que no hay entrelazamiento util)
- Yield: cuantos NV sirven de verdad

Todo MODELO, no medicion. 0 prototipos.
DOI v1.1 intacto: 10.5281/zenodo.24736372 - Este es CHIP REALISTA v3, suplemento.
"""
import os, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

np.random.seed(2026)
OUT = "chip_realista"
os.makedirs(OUT, exist_ok=True)

print("=== CHIP DIAMANTE REALISTA - Modelo completo con errores ===")
print("25 NV, (111), 12C 99.99%, superred sp3/sp2, gate C5, 300K ambiente, 315K local")

# --- Geometria ---
N = 25
coords = np.array([x for x in [-4,-2,0,2,4] for y in [-4,-2,0,2,4]])
# En realidad malla 5x5
xs = np.repeat([-4,-2,0,2,4], 5)
ys = np.tile([-4,-2,0,2,4], 5)
ids = [f"NV_{i:02d}_x{x}_y{y}" for i,(x,y) in enumerate(zip(xs,ys))]

# --- Errores reales por NV (Monte Carlo) ---
pos_err_x = np.random.normal(0, 0.015, N)  # 15 nm
pos_err_y = np.random.normal(0, 0.015, N)
pos_err_z = np.random.normal(0, 0.015, N)  # profundidad 10 nm +/-15 nm
dist_sp2 = np.random.normal(150, 20, N)  # nm, 150 +/-20
dist_sp2 = np.clip(dist_sp2, 80, 220)
tension = np.random.normal(0.08, 0.03, N)  # % , media 0.08, no 0.10 ideal
tension = np.clip(tension, 0.0, 0.18)
gradiente = np.random.normal(0.02, 0.008, N)  # %/um
gradiente = np.clip(gradiente, 0.005, 0.05)
c13_local = np.random.normal(0.01, 0.003, N)  # % 13C local
c13_local = np.clip(c13_local, 0.004, 0.02)
temp_local = np.random.normal(315, 4, N)  # K, laser calienta a 315, no 300
B1_inhom = np.random.normal(1.0, 0.05, N)  # MW inhomogeneidad 5%
contraste = np.random.normal(0.058, 0.008, N)  # 5.8% +/-0.8%
contraste = np.clip(contraste, 0.035, 0.075)
coleccion = np.random.normal(0.48, 0.06, N)  # SIL 48% +/-6%, no 55% ideal
coleccion = np.clip(coleccion, 0.30, 0.60)
foton_rate = coleccion * 17.4  # fotones por lectura, base 17.4 sin SIL

# --- Fisica calibrada ---
GAMMA = 28.0e9
def t2_model(c13, tension_pct, grad, dist, temp):
    # Base fononico depende de T: T2_fonon = 800 * (300/T)^3 aprox
    T2_fonon = 800.0 * (300.0/temp)**3
    k13 = 0.0078
    rate = 1.0/T2_fonon + k13*c13 + 1.0/2000.0
    t2_base = 1.0/rate
    # Tension: factor 1+0.25*t/(t+0.08) max 1.25
    f_t = 1.0 + 0.25*tension_pct/(tension_pct+0.08)
    # Gradiente penaliza
    p_g = 1.0/(1.0 + (grad/0.03)**2)
    # Carga sp2
    p_c = 1.0 - 0.55*np.exp(-dist/50.0)
    return t2_base * f_t * p_g * p_c

def t1_model(temp):
    # Raman T^5, 5 ms a 300K
    A = (1/5000.0)/(300**5)
    return 1.0/(A*temp**5)

def t2star_model(t2_hahn, grad, tension_pct):
    # T2* dominado por ruido estatico: gradiente + tension dispersion + campo residual
    # Modelo: T2* = 1 / (1/30 + k_grad*grad + k_tension*tension)
    # Calibrado para dar ~2 us medio
    rate = 1.0/30.0 + 45*grad + 8*tension_pct
    t2s = 1.0/rate
    # No puede superar T2 Hahn
    return np.minimum(t2s, t2_hahn*0.02)

# Calcular por NV
rows=[]
for i in range(N):
    t2 = t2_model(c13_local[i], tension[i], gradiente[i], dist_sp2[i], temp_local[i])
    t1 = t1_model(temp_local[i])
    t2s = t2star_model(t2, gradiente[i], tension[i])
    # Rabi
    B1 = 1.5 * B1_inhom[i]  # mT
    Omega = GAMMA * (B1*1e-3)/1e6  # MHz
    t_pi_ns = 1000.0/(2*Omega)
    T2_rabi = t2*0.18  # Rabi decae mas rapido que Hahn
    fid_pi = np.exp(-(t_pi_ns/1000)/T2_rabi) * 0.995  # 0.5% error MW
    # Stark gate C5
    Vg = 3.0
    E = Vg/(100e-9)/1e6  # MV/m
    stark = 0.35 * E  # MHz
    linewidth = 1.0/(np.pi*t2s)  # MHz, de T2*
    fom = stark / linewidth
    leakage = 0.18 + 0.02*Vg + np.random.normal(0,0.03)
    leakage = max(leakage, 0.05)
    # Sensibilidad
    T_over = 3.0
    eta = 1.0/(GAMMA*contraste[i]*np.sqrt(foton_rate[i]*t2*1e-6))*np.sqrt(1+T_over/t2)*1e9
    t_snr = (5*eta/1000.0)**2
    # CPMG N=8 mejora ~3.5x sobre Hahn en modelo realista con ruido 1/f
    t2_cpmg = t2 * 3.2
    # Yield: sirve si T2>200 us, fid_pi>98%, FOM>8, contraste>4%
    sirve = (t2>200) and (fid_pi>0.98) and (fom>8) and (contraste[i]>0.04)
    rows.append({
        "ID": ids[i], "x_um": xs[i], "y_um": ys[i],
        "dist_sp2_nm": round(float(dist_sp2[i]),1),
        "tension_%": round(float(tension[i]),3),
        "gradiente_%_um": round(float(gradiente[i]),3),
        "C13_%": round(float(c13_local[i]),4),
        "T_local_K": round(float(temp_local[i]),1),
        "T1_ms": round(float(t1/1000),2),
        "T2star_us": round(float(t2s),2),
        "T2_Hahn_us": round(float(t2),1),
        "T2_CPMG8_us": round(float(t2_cpmg),1),
        "Rabi_MHz": round(float(Omega),1),
        "t_pi_ns": round(float(t_pi_ns),1),
        "Fid_pi_%": round(float(fid_pi*100),2),
        "Stark_MHz": round(float(stark),2),
        "Linewidth_MHz": round(float(linewidth),3),
        "FOM_gate": round(float(fom),1),
        "Leakage_pA": round(float(leakage),2),
        "Contraste": round(float(contraste[i]),3),
        "Coleccion": round(float(coleccion[i]),2),
        "Sens_nT": round(float(eta),2),
        "Tiempo_SNR5_s": round(float(t_snr),4),
        "Sirve": bool(sirve)
    })

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/Chip_Realista_25NV.csv", index=False)
print(df.to_string(index=False))
print(f"\nYield: {df['Sirve'].sum()} / 25 NV sirven ({df['Sirve'].mean()*100:.0f}%)")
print(f"T2 Hahn: media {df['T2_Hahn_us'].mean():.1f} us, mediana {df['T2_Hahn_us'].median():.1f} us, min {df['T2_Hahn_us'].min():.1f} us, max {df['T2_Hahn_us'].max():.1f} us, std {df['T2_Hahn_us'].std():.1f} us")
print(f"T2* : media {df['T2star_us'].mean():.2f} us, min {df['T2star_us'].min():.2f} us, max {df['T2star_us'].max():.2f} us")
print(f"T1: media {df['T1_ms'].mean():.2f} ms")
print(f"Fid pi: media {df['Fid_pi_%'].mean():.2f}%, min {df['Fid_pi_%'].min():.2f}%")
print(f"Sens: media {df['Sens_nT'].mean():.2f} nT, mejor {df['Sens_nT'].min():.2f} nT, peor {df['Sens_nT'].max():.2f} nT")
print(f"Gate FOM: media {df['FOM_gate'].mean():.1f}, min {df['FOM_gate'].min():.1f}")
print(f"Leakage: media {df['Leakage_pA'].mean():.2f} pA, max {df['Leakage_pA'].max():.2f} pA")

# --- 2 qubits: acoplamiento dipolar ---
print("\n[2 qubits] Acoplamiento dipolar entre vecinos 2 um...")
# J dipolar ~ (mu0/4pi)*gamma^2*hbar / r^3 -> en frecuencia: ~ 52 MHz * (1nm/r)^3 ??? Para NV-NV a 2 um, J ~ 0.02 kHz
r_um = 2.0
J_kHz = 52e6 * (1e-3 / r_um)**3 / 1000.0  # aproximado: 52 MHz a 1 nm -> a 2000 nm
# Formula real: J = 52 MHz * (1 nm / r_nm)^3, r=2000 nm -> 52e6 * (1/2000)^3 = 0.0065 Hz, despreciable
J_Hz = 52e6 * (1.0/2000.0)**3
print(f"Distancia vecinos 2 um -> J dipolar {J_Hz:.4f} Hz")
print(f"Tiempo puerta 2 qubits 1/J = {1/J_Hz/3600:.1f} horas. IMPOSIBLE.")
print(f"Para J 10 kHz necesitarias distancia { (52e6/10000)**(1/3):.0f} nm = 17 nm, no 2000 nm.")
print("Conclusion: con matriz 2 um, NO hay computadora de 2 qubits. Es sensor array, no computadora universal.")

# --- Sistema: imagen magnetica ---
print("\n[Sistema] Imagen magnetica con 25 NV...")
# Si usas 25 NV para imagen, cada NV mide campo, SNR total mejora sqrt(N)
eta_array = df['Sens_nT'].mean() / np.sqrt(25)
print(f"Sensibilidad array 25 NV: {eta_array:.2f} nT/sqrtHz")
print(f"Tiempo para imagen SNR5, campo 1 uT, 25 pixeles: {((5*eta_array/1000)**2):.4f} s por pixel, total {((5*eta_array/1000)**2)*25:.3f} s")
print(f"Potencia laser: 25 NV * 1 mW = 25 mW, calentamiento local +15K ya incluido en T_local 315K")
print(f"Potencia MW: 1.5 mT, ~ 2 W pulsado, duty 1% -> 20 mW medio")

# --- Graficos ---
# Mapa T2
plt.figure(figsize=(6,5))
sc = plt.scatter(df['x_um'], df['y_um'], c=df['T2_Hahn_us'], s=300, cmap='viridis', edgecolors='black')
plt.colorbar(sc, label='T2 Hahn (us)')
for _, r in df.iterrows():
    plt.text(r['x_um'], r['y_um'], f"{r['T2_Hahn_us']:.0f}", ha='center', va='center', color='white', fontsize=8, fontweight='bold')
plt.xlabel("x (um)"); plt.ylabel("y (um)")
plt.title("Chip Realista - Mapa T2 Hahn a 300K\n25 NV, 12C 99.99%, superred, gate C5")
plt.grid(alpha=0.3); plt.tight_layout(); plt.savefig(f"{OUT}/Mapa_T2.png", dpi=200); plt.close()

# Histograma T2
plt.figure(figsize=(8,5))
plt.hist(df['T2_Hahn_us'], bins=10, edgecolor='black', alpha=0.7)
plt.axvline(200, color='red', ls='--', label='Umbral util 200 us')
plt.axvline(df['T2_Hahn_us'].mean(), color='green', ls='--', label=f"Media {df['T2_Hahn_us'].mean():.0f} us")
plt.xlabel("T2 Hahn (us)"); plt.ylabel("Numero NV")
plt.title("Chip Realista - Distribucion T2 Hahn, 25 NV a 300K")
plt.grid(alpha=0.3); plt.legend(); plt.tight_layout(); plt.savefig(f"{OUT}/Hist_T2.png", dpi=200); plt.close()

# T2* vs T2
plt.figure(figsize=(8,5))
plt.scatter(df['T2star_us'], df['T2_Hahn_us'], c=df['Sirve'], cmap='RdYlGn', s=80, edgecolors='black')
plt.xlabel("T2* Ramsey (us)"); plt.ylabel("T2 Hahn (us)")
plt.title("Chip Realista - T2* vs T2 Hahn, verde=sirve, rojo=no sirve")
plt.grid(alpha=0.3); plt.tight_layout(); plt.savefig(f"{OUT}/T2star_vs_T2.png", dpi=200); plt.close()

# Sensibilidad
plt.figure(figsize=(8,5))
plt.hist(df['Sens_nT'], bins=10, edgecolor='black', alpha=0.7, color='orange')
plt.axvline(df['Sens_nT'].mean(), color='red', ls='--', label=f"Media {df['Sens_nT'].mean():.1f} nT")
plt.xlabel("Sensibilidad (nT/sqrtHz)"); plt.ylabel("Numero NV")
plt.title("Chip Realista - Distribucion sensibilidad a 300K")
plt.grid(alpha=0.3); plt.legend(); plt.tight_layout(); plt.savefig(f"{OUT}/Hist_Sens.png", dpi=200); plt.close()

# Resumen
with open(f"{OUT}/resumen_chip_realista.txt","w",encoding="utf-8") as f:
    f.write("Carbon Quantum Lab - CHIP DIAMANTE REALISTA - Resumen\n")
    f.write("DOI v1.1 intacto: 10.5281/zenodo.24736372 - Suplemento Chip Realista v3\n")
    f.write("Arquitectura: (111), 12C 99.99%, superred sp3 15nm/sp2 2nm, 150nm, gate C5 capacitivo, 5x5 NV 2um, 300K ambiente 315K local\n\n")
    f.write(f"25 NV Monte Carlo con errores reales:\n")
    f.write(f"T2 Hahn: media {df['T2_Hahn_us'].mean():.1f} us, mediana {df['T2_Hahn_us'].median():.1f} us, min {df['T2_Hahn_us'].min():.1f} us, max {df['T2_Hahn_us'].max():.1f} us, std {df['T2_Hahn_us'].std():.1f} us\n")
    f.write(f"T2* Ramsey: media {df['T2star_us'].mean():.2f} us\n")
    f.write(f"T2 CPMG N=8: media {(df['T2_Hahn_us'].mean()*3.2):.0f} us\n")
    f.write(f"T1: media {df['T1_ms'].mean():.2f} ms\n")
    f.write(f"Rabi: media {df['Rabi_MHz'].mean():.1f} MHz, pi {df['t_pi_ns'].mean():.1f} ns, Fid pi media {df['Fid_pi_%'].mean():.2f}%\n")
    f.write(f"Gate C5: Stark 10.5 MHz, FOM media {df['FOM_gate'].mean():.1f}, leakage media {df['Leakage_pA'].mean():.2f} pA\n")
    f.write(f"Sensibilidad: media {df['Sens_nT'].mean():.2f} nT/sqrtHz, array 25 NV {df['Sens_nT'].mean()/5:.2f} nT/sqrtHz\n")
    f.write(f"Yield: {df['Sirve'].sum()}/25 NV sirven ({df['Sirve'].mean()*100:.0f}%)\n")
    f.write(f"2 qubits: J a 2um = {J_Hz:.4f} Hz, puerta 1/J = {1/J_Hz/3600:.0f} horas, NO hay computadora universal. Es SENSOR ARRAY.\n")
    f.write("\nTodo MODELO con errores, no medicion. 0 prototipos.\n")
    f.write("Lo mas realista: sensor cuantico array a temperatura ambiente, no computadora.\n")

print("\n=== LISTO CHIP REALISTA ===")
print(f"Archivos en {OUT}/")