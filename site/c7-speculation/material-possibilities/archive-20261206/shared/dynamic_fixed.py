"""Alpha 03.2 -- leakage-aware process fidelity + thermal Lindblad proposal.
MODEL ONLY, TRL2, zero C7 devices. No lab data, no device.

What this file fixes vs dynamic.py:
- Phase-fixed basis (track_fixed.py): eigenvector phases fixed, otherwise
  process fidelity is ill-defined (eigh signs are arbitrary).
- Convergence: dt=0.00025 us for PL6 (carrier 51 MHz, w*h=0.08 rad).
  dt=0.001 / 0.0005 OVERSTATE idle leakage 2x for PL6 2 mT rect
  (0.0146 -> converged 0.0074). Reported refinement difference (0.001)
  compares two unconverged results and misses the error.
- Population metrics are NOT gate fidelity. This file adds:
  (a) leakage L = 1 - mean survival in active manifold (8-11),
  (b) active-subspace process fidelity in interaction picture,
  (c) full 12-dim process fidelity vs ideal V (X on n1 in ms=-1, I elsewhere),
  with explicit rotating-frame caveat (see audit).
- Thermal Lindblad: operators from MEASURED T1/T2, not from n_th alone.
  Measured T1 already contains thermal factor (2*n_th+1)*gamma0.
  Do NOT set L_- = sqrt(1/T1) and L_+ = sqrt(n_th/T1) independently;
  that double-counts. Use gamma0 = 1/[T1*(2*n_th+1)].

Thermal numbers at 300 K (for proposal, not for claiming a device):
- PL6 electron f~1.34 GHz -> n_th ~ 4640, T1=146 us, T2=4.62 us
- NV electron f~2.87 GHz -> n_th ~ 2170, T1 UNKNOWN same-sample, T2 UNKNOWN same-sample
- Nuclear f~MHz -> n_th ~ 1e5-1e6, T2* PL6 B = 13 us (Ramsey)
"""
import numpy as np
from scipy.linalg import eigh
from track_fixed import setup_phase_fixed, models

def propagate_lab(e, M, B1, f, T, shape, dt):
    N = int(np.ceil(T/dt)); h = T/N; U = np.eye(12, dtype=complex)
    for start in range(0, N, 1024):
        t = (np.arange(start, min(start+1024, N))+.5)*h
        env = np.ones_like(t) if shape == 'rect' else np.sin(np.pi*t/T)**2
        H = np.diag(e-e.mean())[None, :, :] + (B1*env*np.cos(2*np.pi*f*t))[:, None, None]*M[None, :, :]
        w, v = np.linalg.eigh(H)
        P = (v*np.exp(-2j*np.pi*h*w)[:, None, :]) @ v.conj().transpose(0, 2, 1)
        for p in P:
            U = p @ U
    return U

def ideal_V():
    V = np.eye(12, dtype=complex)
    V[8, 8] = 0; V[10, 10] = 0; V[8, 10] = 1; V[10, 8] = 1
    V[9, 9] = 0; V[11, 11] = 0; V[9, 11] = 1; V[11, 9] = 1
    return V

def leakage_and_fidelity(U, e, T):
    # Lab-frame U -> U_I = U0(T)^dagger U, U0 = exp(-i H0 T).
    # CAVEAT: this removes only final free-evolution phase. True interaction
    # picture requires propagating H_I(t)=U0(t)^dag H_drive(t) U0(t).
    # For a rigorous gate fidelity, propagate in rotating frame at carrier f
    # (see audit Sec. 6). This function reports the U0^dag U estimate and
    # flags it as an estimate, not a converged gate fidelity.
    phases = np.exp(-2j*np.pi*(e-e.mean())*T)
    UI = np.diag(np.conj(phases)) @ U
    V = ideal_V()
    F_full = abs(np.trace(V.conj().T @ UI))**2 / 144
    F_active = abs(np.trace(V[8:12, 8:12].conj().T @ UI[8:12, 8:12]))**2 / 16
    P = np.abs(UI)**2
    leak = 1 - float(np.mean([np.sum(P[8:12, i]) for i in range(8, 12)]))
    return dict(F_full_estimate=F_full, F_active_estimate=F_active,
                leakage=leak, F_leak_estimate=(1-leak)*F_active,
                UI_active_phases_deg=[float(np.angle(UI[10, 8], deg=True)),
                                      float(np.angle(UI[11, 9], deg=True))])

def thermal_lindblad_rates(f_MHz, T1_us, T2_us, T_K=300.0):
    """Return gamma0, n_th, T_phi for a two-level transition.
    n_th = 1/(exp(hf/kT)-1), hf/kT = f / (kT/h), kT/h = 20.8366 GHz/K = 20836.6 MHz/K.
    gamma0 = 1/[T1*(2*n_th+1)]  (spontaneous rate, s.t. (2*n_th+1)*gamma0 = 1/T1)
    1/T_phi = 1/T2 - 1/(2*T1)  (pure dephasing, must be >=0 else T2 exceeds 2*T1 limit)
    """
    kT_h_MHz = 20836.6 * T_K  # MHz, kB/h = 20.8366 GHz/K
    x = f_MHz / kT_h_MHz
    n_th = 1.0/(np.exp(x)-1.0) if x > 1e-9 else kT_h_MHz/f_MHz
    gamma0_per_us = 1.0/(T1_us*(2*n_th+1)) if T1_us else 0.0
    inv_Tphi = 1.0/T2_us - 1.0/(2*T1_us) if T1_us and T2_us else None
    return dict(f_MHz=f_MHz, T_K=T_K, n_th=float(n_th),
                gamma0_per_us=float(gamma0_per_us),
                Lminus_rate_per_us=float(np.sqrt((n_th+1)*gamma0_per_us)) if gamma0_per_us else None,
                Lplus_rate_per_us=float(np.sqrt(n_th*gamma0_per_us)) if gamma0_per_us else None,
                inv_Tphi_per_us=float(inv_Tphi) if inv_Tphi is not None else None)

if __name__ == '__main__':
    for name, model in models.items():
        e, M, _ = setup_phase_fixed(model)
        f = float(np.mean([abs(e[8]-e[10]), abs(e[9]-e[11])]))
        rate = float(np.mean([abs(M[8, 10]), abs(M[9, 11])]))
        print(f"\n{name} carrier {f:.6f} MHz rate {rate:.6f} MHz/mT")
        for B1, shape in [(0.5, 'rect'), (0.5, 'sin2'), (2.0, 'rect'), (2.0, 'sin2')]:
            nominal = 1/(2*B1*rate)*(2 if shape == 'sin2' else 1); T = min(5., nominal)
            dt = 0.00025 if name == 'PL6' else 0.001
            U = propagate_lab(e, M, B1, f, T, shape, dt)
            out = leakage_and_fidelity(U, e, T)
            P = np.abs(U)**2
            active = float(np.mean([P[10, 8], P[11, 9], P[8, 10], P[9, 11]]))
            print(f"  B1={B1} {shape} T={T:.4f} dt={dt} active_pop={active:.6f} "
                  f"F_active_est={out['F_active_estimate']:.6f} leak={out['leakage']:.6f} "
                  f"F_leak_est={out['F_leak_estimate']:.6f}")
    print("\nThermal Lindblad rates (proposal):")
    print(" PL6 electron:", thermal_lindblad_rates(1340.4, 146.0, 4.62))
    print(" PL6 nuclear (50.98 MHz):", thermal_lindblad_rates(50.986, 1e6, 13.0))