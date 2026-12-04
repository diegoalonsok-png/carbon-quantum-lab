import torch, math
# C7 P0 en PyTorch - CORREGIDO v9.2 - Modelo Fermi-Dirac
# P = 1/(1+exp(-alpha*q*Vg/kT))  [P=0.5 sin gate]
# P0 PASA si Vg_97 <=5V (practico) o <=10V (limite)
# alpha = eficiencia de gate (0.002-0.01 realista en diamante grueso por screening)
# NO usar 2*beta: eso duplicaba el efecto y daba P0 trivial. Corregido 4 Dec 2026.
import torch
kT_eV = 0.02585
def P_NV_minus(Vg, alpha=0.01):
    # Vg puede ser tensor torch o float
    return torch.sigmoid(alpha * Vg / kT_eV) if isinstance(Vg, torch.Tensor) else 1/(1+math.exp(-alpha*Vg/kT_eV))
def Vg_97(alpha=0.01):
    return math.log(32.3)*kT_eV/alpha
def test_P0(alpha=0.01):
    v = Vg_97(alpha)
    return {"alpha": alpha, "Vg_97": v, "P0_pasa_5V": v<=5, "P0_pasa_10V": v<=10, "P_5V": float(P_NV_minus(5.0, alpha)), "P_10V": float(P_NV_minus(10.0, alpha))}
if __name__ == "__main__":
    for a in [0.002, 0.005, 0.01, 0.02, 0.05]:
        print(test_P0(a))
