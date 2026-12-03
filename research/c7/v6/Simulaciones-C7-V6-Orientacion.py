"""
C7 v6 — Motor 2: Addressing por orientacion
Reemplaza Stark (v5) por clases de orientacion NV
B // [111], gamma=28 GHz/T, D=2.87 GHz
Separacion alineada vs desalineada = 2*gamma*B*(2/3)
Seed 20261203 — MODEL
"""
import numpy as np
rng = np.random.default_rng(20261203)
gamma=28.0
def separation(B_mT, N=1000000):
    B=B_mT/1000.0
    dB=rng.normal(0,0.1/1000.0,N)
    strain=rng.normal(0,0.001,N)
    sep_GHz=2*gamma*B*(2/3)+2*gamma*dB*(2/3)+strain
    return sep_GHz*1000 # MHz
if __name__=="__main__":
    for B in [1,2,5,10]:
        s=separation(B)
        print(f"B={B} mT -> sep {np.median(s):.1f} MHz, >30 MHz: {(s>30).mean()*100:.2f}%")
