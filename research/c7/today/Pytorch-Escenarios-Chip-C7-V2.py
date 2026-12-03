
"""
PyTorch-logica - Escenarios Chip C7 v2 (implementado en numpy porque torch no esta en sandbox, misma matematica)
"""
import numpy as np, pandas as pd, os, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import erf, sqrt
from scipy.stats import binom

np.random.seed(42)
OUT="pytorch_escenarios_C7"
os.makedirs(OUT, exist_ok=True)
print("=== PyTorch-logica - Escenarios Chip C7 v2 ===")
print("Matematica identica a torch: J=52MHz*(1/d)^3*2, tCZ=1/(2J), fid=exp(-t/T2)*carga*0.98")
print("Monte Carlo 20000 trials por escenario con Bernoulli")

escenarios = {
    "A_Baseline_32_sin_nada":       [20, 20.0, 12.0, 0.92, 1, 1.00, 0, 32, 0.70],
    "B_Solo_confinamiento":         [20, 7.5,  3.0, 0.92, 1, 1.00, 0, 32, 0.70],
    "C_Reintento_x3":               [20, 7.5,  3.0, 0.92, 3, 1.00, 0, 32, 0.70],
    "D_Correlacion_strain":         [20, 7.5,  3.0, 0.92, 1, 1.38, 0, 32, 0.70],
    "E_Modular_8x4":                [20, 7.5,  3.0, 0.92, 2, 1.00, 1, 32, 0.70],
    "F_Combinado_Todo":             [20, 7.5,  3.0, 0.97, 3, 1.38, 1, 32, 0.95],
    "G_Demo_1_pareja":              [20, 7.5,  3.0, 0.92, 3, 1.38, 0, 1,  0.95],
    "H_Demo_4_celdas":              [20, 7.5,  3.0, 0.92, 3, 1.38, 0, 4,  0.95],
    "I_Chip_8_celdas":              [20, 7.5,  3.0, 0.92, 3, 1.38, 0, 8,  0.95],
    "J_Chip_16_celdas":             [20, 7.5,  3.0, 0.97, 3, 1.38, 1, 16, 0.95],
    "K_Chip_32_carga97":            [20, 7.5,  3.0, 0.97, 3, 1.38, 0, 32, 0.95],
    "L_Pareja_5nm_no_dir":          [20, 5.0,  3.0, 0.92, 3, 1.38, 0, 32, 0.40],
    "M_Celda_25nm_lenta":           [25, 12.0, 3.0, 0.92, 3, 1.00, 0, 32, 0.70],
    "N_Sin_confinamiento":          [20, 7.5, 12.0, 0.92, 3, 1.00, 0, 32, 0.70],
    "O_Optimo_PyTorch":             [20, 7.2,  2.5, 0.97, 4, 1.45, 1, 16, 0.97],
}

def evaluar(params, Nmc=20000):
    celda, dist, Lconf, p_carga, m_reint, corr, modular, n_celdas, p_dir = params
    J = 52e6 * (1.0/dist)**3 * 2.0
    t_cz = 1.0/(2*J)*1e6
    fid = np.exp(-t_cz/420.0)*p_carga*0.98
    p_quedarse = erf((celda/2)/(sqrt(2)*Lconf))
    p_base = 0.85*0.72*0.88*0.65*p_carga*0.89*p_dir*0.85 * p_quedarse * corr
    p_eff = 1 - (1-p_base)**m_reint
    trials = np.random.binomial(int(n_celdas), float(p_eff), Nmc)
    media = trials.mean()
    if n_celdas==1:
        k_req=1
    elif n_celdas<=4:
        k_req=max(1,int(n_celdas*0.75))
    else:
        k_req=max(4,int(n_celdas*0.35))
    p_exito = (trials>=k_req).mean()
    construible = (J/1000>100) and (fid*100>80) and (p_exito>0.80) and (t_cz<5.0)
    score = p_exito*40 + fid*30 + min(J/1000/300,1.0)*20 + max(0,(5-t_cz)/5)*10
    return {"J_kHz":J/1000,"t_CZ_us":t_cz,"Fid_CZ_%":fid*100,"P_quedarse":p_quedarse,"P_celda_base":p_base,"P_celda_eff":p_eff,"Media_celdas":media,"k_req":k_req,"P_exito":p_exito,"Score":score,"Construible":construible}

rows=[]
for nombre, params in escenarios.items():
    res=evaluar(params)
    rows.append({"Escenario":nombre, **res, "n_celdas":int(params[7]), "Reintento":int(params[4]), "Carga":params[3]})
    print(f"{nombre}: J {res['J_kHz']:.1f} kHz, tCZ {res['t_CZ_us']:.2f} us, Fid {res['Fid_CZ_%']:.1f}%, Pcelda {res['P_celda_eff']:.3f}, Media {res['Media_celdas']:.1f}/{int(params[7])}, Pexito(>={res['k_req']}) {res['P_exito']*100:.1f}%, Score {res['Score']:.1f}, Construible={res['Construible']}")

df=pd.DataFrame(rows).sort_values("Score",ascending=False)
df.to_csv(f"{OUT}/Escenarios_PyTorch.csv",index=False)
print("\n=== RANKING ===")
print(df[["Escenario","J_kHz","t_CZ_us","Fid_CZ_%","P_celda_eff","Media_celdas","P_exito","Score","Construible"]].to_string(index=False))
mejor=df.iloc[0]
print(f"\nMEJOR: {mejor['Escenario']} Score {mejor['Score']:.1f}")

# Optimizacion simple grid search (como haria torch con gradiente)
best=None
for dist in np.linspace(5,12,15):
    for L in [2.0,2.5,3.0,4.0]:
        for carga in [0.92,0.97]:
            J=52e6*(1/dist)**3*2
            t=1/(2*J)*1e6
            fid=np.exp(-t/420)*carga*0.98
            pq=erf(10/(sqrt(2)*L))
            penalty = 0.5/(1+np.exp((dist-6)*2)) if dist<6 else 0  # penalizar <6nm
            score = fid*0.4 + pq*0.3 + min(J/300000,1)*0.3 - penalty
            if best is None or score>best[0]:
                best=(score,dist,L,carga)
print(f"Optimo grid: dist {best[1]:.2f} nm, L {best[2]:.2f} nm, carga {best[3]:.3f}, score {best[0]:.3f}")

plt.figure(figsize=(10,6))
df_sorted=df.sort_values("Score")
plt.barh(df_sorted["Escenario"], df_sorted["Score"], color=["green" if c else "red" for c in df_sorted["Construible"]])
plt.xlabel("Score construibilidad 0-100"); plt.title("PyTorch - Ranking escenarios C7 v2 (verde=construible)")
plt.tight_layout(); plt.savefig(f"{OUT}/Ranking_PyTorch.png", dpi=200); plt.close()

plt.figure(figsize=(8,5))
plt.scatter(df["P_celda_eff"], df["P_exito"]*100, s=100, c=df["Score"], cmap="viridis")
for _, r in df.iterrows():
    plt.text(r["P_celda_eff"], r["P_exito"]*100+2, r["Escenario"][:12], fontsize=7)
plt.xlabel("P celda efectiva"); plt.ylabel("P exito chip (%)"); plt.title("P celda vs P exito")
plt.grid(alpha=0.3); plt.tight_layout(); plt.savefig(f"{OUT}/Pcelda_vs_Pexito.png", dpi=200); plt.close()

with open(f"{OUT}/resumen_pytorch.txt","w",encoding="utf-8") as f:
    f.write(f"Mejor: {mejor['Escenario']} Score {mejor['Score']:.1f}\n")
    f.write(f"Optimo: dist {best[1]:.2f} nm, L {best[2]:.2f} nm, carga {best[3]}\n")
    for _, r in df.iterrows():
        f.write(f"{r['Escenario']}: Score {r['Score']:.1f}, Construible {r['Construible']}, Pexito {r['P_exito']*100:.1f}%\n")
print("LISTO")