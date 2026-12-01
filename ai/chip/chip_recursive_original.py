import torch, torch.nn as nn
import json, numpy as np

# Recursivo acotado para chip hibrido diamante + tricapa grafeno
# Idea: modelo predice -> ajusta V+ / V- -> vuelve a predecir
# Corta cuando el cambio es menor a epsilon o llega a max_iter

class ChipNet(nn.Module):
    def __init__(self):
        super().__init__()
        self.b = nn.Sequential(nn.Linear(8,128), nn.ReLU(), nn.Linear(128,128), nn.ReLU(), nn.Linear(128,64), nn.ReLU())
        self.r = nn.Linear(64,4)
        self.c = nn.Linear(64,2)
    def forward(self,x):
        h=self.b(x)
        return self.r(h), torch.sigmoid(self.c(h))

def evaluar_recursivo(model, scaler_X, scaler_y, Vp_init=1.0, Vm_init=-1.0, Vsd=10.0, T=0.3, fuga=0.4, ruido=0.3, max_iter=50, epsilon=0.1, lr_voltaje=0.5):
    # Estado inicial
    Vp, Vm = Vp_init, Vm_init
    historia = []
    prev = None
    model.eval()
    with torch.no_grad():
        for i in range(max_iter):
            D = abs(Vp - Vm) / 10.0
            E = (Vp - Vm) / 10.0
            x = np.array([[Vp, Vm, Vsd, T, D, E, fuga, ruido]], dtype=np.float32)
            xs = scaler_X.transform(x)
            pr, pc = model(torch.tensor(xs))
            pr_real = scaler_y.inverse_transform(pr.numpy())[0]
            bandgap, Isd, T2, est = pr_real
            viable = float(pc[0,0])
            historia.append({"iter": i, "Vp": float(Vp), "Vm": float(Vm), "D": float(D), "bandgap": float(bandgap), "Isd": float(Isd), "T2": float(T2), "est": float(est), "viable": viable})
            # Criterio de corte: convergencia
            if prev is not None:
                delta = abs(bandgap - prev[0]) + abs(T2 - prev[1])
                if delta < epsilon and viable > 0.85:
                    print(f"Convergio en iter {i} delta {delta:.3f}")
                    break
            prev = (bandgap, T2)
            # Ajuste recursivo: si gap bajo, subir campo. Si T2 bajo, bajar fuga/ruido efectivo bajando campo
            # Control proporcional simple
            if bandgap < 80:
                Vp += lr_voltaje * 0.3
                Vm -= lr_voltaje * 0.3
            elif bandgap > 105:
                Vp -= lr_voltaje * 0.1
                Vm += lr_voltaje * 0.1
            # Clip para no romper hBN: max 5V
            Vp = max(-5, min(5, Vp))
            Vm = max(-5, min(5, Vm))
            # Si ya es viable y estable 3 iter seguidas, cortar
            if len(historia) >= 3 and all(h["viable"] > 0.9 for h in historia[-3:]):
                print(f"Estable 3 iter seguidas, corto en {i}")
                break
        else:
            print(f"No convergio en {max_iter} iter, devuelvo mejor iter")
    # Mejor iter = max T2 * estabilidad
    mejor = max(historia, key=lambda h: h["T2"] * h["est"])
    return mejor, historia

if __name__ == "__main__":
    print("Ejemplo de uso:")
    print("from chip_recursive import evaluar_recursivo")
    print("mejor, hist = evaluar_recursivo(model, scaler_X, scaler_y, Vp_init=1.0, Vm_init=-1.0)")
    print("Esto NO corre al infinito: max_iter=50, epsilon=0.1, clip +-5V")
    print("Si lo corres en GitHub Actions, pone timeout-minutes: 10 en el workflow")