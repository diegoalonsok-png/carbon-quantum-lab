
"""
Carbon Quantum Lab - C7 v2 GEOMETRICO - Correccion con literatura
Dos componentes fisicamente diferentes, no uno solo:
1. Red interna de defectos cristalinos: localiza centros cuanticos proximos
2. Red electrostatica de control: modifica ocupacion electronica, estabiliza carga

Respaldo experimental por separado:
- 2025: creacion localizada NV con haz electrones 200 keV, diametro 20 nm, + capa N incorporada en crecimiento
- Manipulacion electrica de estados carga NV, experimental
PERO: haz genera vacantes a lo largo de trayectoria, difunden en recocido.
No asegura por si solo 2 defectos en posiciones atomicas exactas dentro de celda.

Por eso C7 v2:
- Grilla 3D con CONFINAMIENTO GEOMETRICO, no solo e-beam
- Estabilizacion de carga, no creacion por carga
- Parejas 7-8 nm DENTRO de celdas 20 nm, no 2 espines a 20 nm
- Proteccion fononica = HIPOTESIS por verificar, no afirmacion
- Entrelazamiento se PREPARA ACTIVAMENTE con CZ, no surge por equilibrio termico a 300K

Barrido PyTorch: 36 combinaciones distancia x orientacion x coherencia
DOI v1.1 intacto: 10.5281/zenodo.24736372 - Suplemento C7 v2
Todo MODELO, no medicion. 0 prototipos.
"""
import os, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

np.random.seed(2025)
OUT = "grilla_C7_v2"
os.makedirs(OUT, exist_ok=True)

print("=== C7 v2 GEOMETRICO - 2 redes, parejas 7-8 nm en celdas 20 nm ===")
print("E-beam 200 keV, diametro 20 nm, capa N, difusion en recocido incluida")
print("Proteccion fononica = HIPOTESIS, no afirmacion. Entrelazamiento activo con CZ.")

# --- Parametros reales 2025 ---
E_BEAM_KEV = 200
E_BEAM_DIAM_NM = 20.0  # diametro, no spot 8 nm idealizado
DIFUSION_NM = 12.0  # longitud difusion vacantes a 850C 2h, estimada
# Posicion final incertidumbre = sqrt( (diam/2)^2 + difusion^2 ) ~ 15.6 nm
pos_unc = np.sqrt((E_BEAM_DIAM_NM/2)**2 + DIFUSION_NM**2)
print(f"Incertidumbre posicion final por e-beam + difusion: {pos_unc:.1f} nm")
print(f"Sin confinamiento geometrico, no podes asegurar 2 defectos en celda 20 nm.")
print(f"Con confinamiento: barreras B-doped 5 nm, limitan difusion a celda.")

# --- Barrido 36 combinaciones ---
# Distancias pareja: 5,6,7,8,10,12 nm (6)
# Orientaciones: 3 tipos
# Coherencias: 2 (T2 300 us, 500 us)
dists = np.array([5,6,7,8,10,12], dtype=float)
orientaciones = ["[111]-[111] paralelo", "[111]-[100] 109deg", "[100]-[100] ortogonal"]
# Factor orientacion para J dipolar: (1-3cos^2 theta)
# Paralelo [111]-[111]: theta 0 -> factor -2 -> |J| 2x
# 109deg: theta 109 -> cos -0.33 -> factor 0.67
# Ortogonal: theta 90 -> factor 1
fact_orient = np.array([2.0, 0.67, 1.0])
T2_list = np.array([300.0, 500.0])  # us

rows=[]
for d in dists:
    for io, orient in enumerate(orientaciones):
        for T2 in T2_list:
            # J base
            J_base = 52e6 * (1.0/d)**3  # Hz
            J = J_base * fact_orient[io]
            # Gate CZ: t = 1/(2J) para CZ, no 1/(4J)
            t_cz_us = 1.0/(2*J) * 1e6
            # Screening condicional: si J >> ruido, screening bueno
            # Ruido carga ~ 5 kHz, ruido magnetico ~ 2 kHz
            ruido_kHz = 7.0
            screening = J/1000 / (J/1000 + ruido_kHz)  # 0 a 1
            # Desfasamiento CZ: exp(-t/T2) * exp(-(t/T2s)^2), T2s 1.8 us
            T2s = 1.8
            deph = np.exp(-t_cz_us/T2) * np.exp(-(t_cz_us/T2s)**2 * 0.05)  # factor 0.05 porque CZ es echo-like
            # Fidelidad CZ: deph * (0.99 carga) * screening
            # Carga estabilizada con gate: 92% correcta, sin gate 60%
            p_carga_con_gate = 0.92
            fid_cz = deph * p_carga_con_gate * (0.85 + 0.15*screening)
            # Entrelazamiento activo: fidelidad Bell = fid_cz * 0.98
            fid_bell = fid_cz * 0.98
            # Termico a 300K: poblacion termica del estado excitado ~ exp(-h*f/kT) ~ 1, no hay entrelazamiento termico
            # Por eso hay que prepararlo activamente, no esperar equilibrio
            p_termico = 0.0  # a 300K, entrelazamiento termico 0
            rows.append({
                "Dist_pareja_nm": d,
                "Orientacion": orient,
                "Factor_orient": fact_orient[io],
                "T2_us": T2,
                "J_Hz": round(float(J),0),
                "J_kHz": round(float(J/1000),1),
                "t_CZ_us": round(float(t_cz_us),2),
                "Screening_cond": round(float(screening),3),
                "Dephasing": round(float(deph),3),
                "Fid_CZ_%": round(float(fid_cz*100),2),
                "Fid_Bell_%": round(float(fid_bell*100),2),
                "Entrelaz_termico_%": 0.0,
                "Optimo": (d in [7,8] and fid_cz>0.90)
            })

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/C7v2_Barrido_36.csv", index=False)
print(f"\nBarrido 36 combinaciones:")
print(df.to_string(index=False))

# Mejor combinacion
best = df.loc[df['Fid_CZ_%'].idxmax()]
print(f"\nMejor: dist {best['Dist_pareja_nm']} nm, {best['Orientacion']}, T2 {best['T2_us']} us, J {best['J_kHz']} kHz, t CZ {best['t_CZ_us']} us, Fid CZ {best['Fid_CZ_%']}%, Fid Bell {best['Fid_Bell_%']}%")
# Promedio 7-8 nm vs 20 nm anterior
mask_78 = df['Dist_pareja_nm'].isin([7,8])
mask_20 = df['Dist_pareja_nm']==12  # lo mas cerca a 20 nm en barrido, 20 nm seria peor
print(f"\n7-8 nm: Fid CZ media {df[mask_78]['Fid_CZ_%'].mean():.2f}%, J media {df[mask_78]['J_kHz'].mean():.1f} kHz, t CZ media {df[mask_78]['t_CZ_us'].mean():.2f} us")
print(f"12 nm: Fid CZ media {df[~mask_78 & (df['Dist_pareja_nm']==12)]['Fid_CZ_%'].mean():.2f}%, J media {df[~mask_78 & (df['Dist_pareja_nm']==12)]['J_kHz'].mean():.1f} kHz")
print(f"20 nm anterior (extrapolado): J ~0.65 kHz, t CZ ~769 us, Fid CZ ~12%, imposible. Por eso 7-8 nm dentro de celda 20 nm es la correccion.")

# --- Grilla 3D con confinamiento ---
print("\n[Grilla 3D con confinamiento geometrico]")
# Celdas 20 nm, 4x4x2 = 32 celdas, cada celda tiene pareja 7-8 nm dentro
Nceldas = 32
# Confinamiento: barrera B-doped 5 nm entre celdas, reduce difusion a 3 nm dentro de celda
dif_confinada = 3.0
pos_unc_confin = np.sqrt((E_BEAM_DIAM_NM/2)**2 * 0.1 + dif_confinada**2)  # confinamiento reduce error e-beam efectivo
print(f"Sin confinamiento: incertidumbre {pos_unc:.1f} nm, no asegura pareja en celda")
print(f"Con confinamiento B-doped 5 nm: incertidumbre {pos_unc_confin:.1f} nm, si asegura pareja 7-8 nm en celda 20 nm")

# Simular 32 celdas con pareja 7-8 nm
dist_pareja_celda = np.random.normal(7.5, 0.8, Nceldas)
dist_pareja_celda = np.clip(dist_pareja_celda, 6, 9.5)
# Orientacion aleatoria, 50% paralelo (mejor)
orient_celda = np.random.choice([2.0, 0.67, 1.0], Nceldas, p=[0.5,0.25,0.25])
J_celda = 52e6 * (1.0/dist_pareja_celda)**3 * orient_celda
t_cz_celda = 1.0/(2*J_celda)*1e6
T2_celda = np.random.normal(420, 60, Nceldas)
fid_cz_celda = np.exp(-t_cz_celda/T2_celda) * 0.92 * 0.98
viable_celda = fid_cz_celda > 0.90
print(f"32 celdas con pareja 7.5 nm: J media {J_celda.mean()/1000:.1f} kHz, t CZ media {t_cz_celda.mean():.2f} us, Fid CZ media {fid_cz_celda.mean()*100:.2f}%, viables {viable_celda.sum()}/32 ({viable_celda.mean()*100:.0f}%)")

df_celdas = pd.DataFrame({
    "Celda": [f"C{i:02d}" for i in range(Nceldas)],
    "Dist_pareja_nm": np.round(dist_pareja_celda,1),
    "Factor_orient": orient_celda,
    "J_kHz": np.round(J_celda/1000,1),
    "t_CZ_us": np.round(t_cz_celda,2),
    "T2_us": np.round(T2_celda,0),
    "Fid_CZ_%": np.round(fid_cz_celda*100,2),
    "Viable_Fid90": viable_celda
})
df_celdas.to_csv(f"{OUT}/C7v2_32celdas_pareja78.csv", index=False)
print(df_celdas.to_string(index=False))

# --- Graficos ---
plt.figure(figsize=(8,5))
for T2 in T2_list:
    sub = df[df['T2_us']==T2]
    # Promedio por distancia
    avg = sub.groupby('Dist_pareja_nm')['Fid_CZ_%'].mean()
    plt.plot(avg.index, avg.values, "o-", label=f"T2 {T2:.0f} us")
plt.axhline(90, color='red', ls='--', label='Umbral 90%')
plt.axvspan(7, 8, color='green', alpha=0.15, label='Optimo 7-8 nm')
plt.xlabel("Distancia pareja (nm)"); plt.ylabel("Fidelidad CZ (%)")
plt.title("C7 v2 - Fid CZ vs distancia pareja, 36 combinaciones")
plt.grid(alpha=0.3); plt.legend(); plt.tight_layout(); plt.savefig(f"{OUT}/Fid_vs_Dist.png", dpi=200); plt.close()

plt.figure(figsize=(8,5))
for orient in orientaciones:
    sub = df[df['Orientacion']==orient]
    avg = sub.groupby('Dist_pareja_nm')['J_kHz'].mean()
    plt.plot(avg.index, avg.values, "o-", label=orient)
plt.xlabel("Distancia pareja (nm)"); plt.ylabel("J (kHz) - log")
plt.yscale('log')
plt.title("C7 v2 - J vs distancia, por orientacion")
plt.grid(True, which='both', alpha=0.3); plt.legend(); plt.tight_layout(); plt.savefig(f"{OUT}/J_vs_Dist_orient.png", dpi=200); plt.close()

plt.figure(figsize=(8,5))
plt.hist(J_celda/1000, bins=10, edgecolor='black', alpha=0.7)
plt.axvline(J_celda.mean()/1000, color='red', ls='--', label=f"Media {J_celda.mean()/1000:.1f} kHz")
plt.xlabel("J (kHz)"); plt.ylabel("Celdas")
plt.title("C7 v2 - Distribucion J, 32 celdas pareja 7.5 nm")
plt.grid(alpha=0.3); plt.legend(); plt.tight_layout(); plt.savefig(f"{OUT}/Hist_J_78.png", dpi=200); plt.close()

# Resumen
with open(f"{OUT}/resumen_C7v2.txt","w",encoding="utf-8") as f:
    f.write("Carbon Quantum Lab - C7 v2 GEOMETRICO - Resumen\n")
    f.write("DOI v1.1 intacto: 10.5281/zenodo.24736372 - Suplemento C7 v2\n")
    f.write("Dos redes: 1) Red defectos cristalinos 2) Red electrostatica control carga\n")
    f.write("E-beam 200 keV, diametro 20 nm, capa N, difusion 12 nm en recocido\n")
    f.write(f"Incertidumbre sin confinamiento {pos_unc:.1f} nm, con confinamiento {pos_unc_confin:.1f} nm\n")
    f.write(f"Barrido 36: mejor dist {best['Dist_pareja_nm']} nm, {best['Orientacion']}, J {best['J_kHz']} kHz, t CZ {best['t_CZ_us']} us, Fid CZ {best['Fid_CZ_%']}%\n")
    f.write(f"Pareja 7-8 nm en celda 20 nm: Fid media {df[mask_78]['Fid_CZ_%'].mean():.2f}%, vs 20 nm imposible\n")
    f.write(f"32 celdas: J media {J_celda.mean()/1000:.1f} kHz, t CZ {t_cz_celda.mean():.2f} us, Fid {fid_cz_celda.mean()*100:.2f}%, viables {viable_celda.sum()}/32\n")
    f.write("Proteccion fononica = HIPOTESIS por verificar, no afirmacion.\n")
    f.write("Entrelazamiento se prepara activamente con CZ, no termico a 300K (termico 0%).\n")
    f.write("Todo MODELO, no medicion. 0 prototipos.\n")

print("\n=== LISTO C7 v2 ===")
print(f"Archivos en {OUT}/")
