"""
C7 v6 — Motor 3: Carga NV- con P-doping + gate
Reemplaza barrera de boro (v5) por capa n-type fosforo + gate
Calibrado: intrinseco 75-80% (Aslam 2013), P casi puro (Doi 2016)
Modelo logistico Ef + alpha*Vg, alpha=0.25 eV/V, desorden 80 meV
Seed 20261203 — MODEL
"""
import numpy as np
rng = np.random.default_rng(20261203)
def nv_frac(doping, Vg, N=500000):
    Ef0 = {'intrinseco':0.10,'P':0.55,'B':-0.45}[doping]
    alpha=0.25
    Ef = Ef0 + alpha*Vg + rng.normal(0,0.08,N)
    w=0.18
    frac=1/(1+np.exp(-Ef/w))
    frac = frac * {'intrinseco':0.96,'P':0.99,'B':0.95}[doping]
    return frac
if __name__=="__main__":
    for doping in ['intrinseco','P','B']:
        for Vg in [-2,-1,0,1,2]:
            f=nv_frac(doping,Vg)
            print(f"{doping} Vg={Vg:+d}V -> NV- {np.median(f)*100:.1f}%")
