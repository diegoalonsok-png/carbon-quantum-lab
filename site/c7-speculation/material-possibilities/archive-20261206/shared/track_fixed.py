"""Alpha 03.2 -- phase-fixed tracking (MODEL ONLY, TRL2).

Fix vs track.py:
- Eigenvector phases FIXED at every B step: overlap with previous step made
  positive real, and final dominant bare component made positive real.
  track.py uses |overlap|^2 for assignment, which is phase-blind. eigh()
  returns arbitrary signs per eigenvector, so M[8,10] and M[9,11] can appear
  with opposite signs (artifact) even though the physical drive is common.
  With phase fixing, M[8,10] and M[9,11] have the SAME sign (NV +0.0243,
  PL6 +1.69 MHz/mT). Population metrics are phase-invariant and unchanged
  (diff < 2e-13), but any phase-sensitive fidelity MUST use this basis.
- Step-halving test in track.py (0.25 vs 0.125 mT) is NOT a convergence test:
  eigenvalues do not depend on step, so error 0.0 is trivial. Real convergence
  is in dynamic.py dt (see dynamic_fixed.py).
- Second nuclei remain HYPOTHETICAL (not in materials.json): NV 13C
  A=[0.25,0.25,0.4] MHz, PL6 29Si A=[0.65,0.65,1.2] MHz. No source.
  PL6 D/E from PL6 A, A from PL6 B (cross-sample).
- A1 sign sensitivity: flipping global sign of A1 shifts carrier by
  NV +0.178 MHz, PL6 +10.63 MHz (see audit). dynamic.py uses + only.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linear_sum_assignment
from benchmark_corrected import build_full_hamiltonian, Svec, Ivec_half
GE = 28024.95164
models = {'NV': (2870, 0, -4.317266, 10.708, [3.65, 3.65, 3.03], [.25, .25, .4]),
          'PL6': (1340.4, 6.95, 10.708, -8.465, [93.1, 93.1, 56.5], [.65, .65, 1.2])}

def setup_phase_fixed(model, B_max_mT=20.0, n_steps=61):
    D, E, g1, g2, a1, a2 = model
    nuclei = [dict(I=.5, gamma_n_MHz_per_T=g, A_MHz=np.diag(a)) for g, a in [(g1, a1), (g2, a2)]]
    k = lambda a, b, c: np.kron(np.kron(a, b), c)
    Mbare = (GE*k(Svec[0], np.eye(2), np.eye(2))
             - g1*k(np.eye(3), Ivec_half[0], np.eye(2))
             - g2*k(np.eye(3), np.eye(2), Ivec_half[0]))/1000
    prev = np.eye(12)
    for B in np.linspace(5, B_max_mT, n_steps):
        H, _, _ = build_full_hamiltonian((0, 0, B/1000), D, E, GE, nuclei)
        e, v = eigh(H)
        r, c = linear_sum_assignment(-abs(prev.conj().T @ v)**2)
        v = v[:, c[np.argsort(r)]]; e = e[c[np.argsort(r)]]
        for i in range(12):
            ov = np.vdot(prev[:, i], v[:, i])
            if abs(ov) > 1e-12:
                v[:, i] *= np.conj(ov)/abs(ov)
        prev = v
    for i in range(12):
        if abs(v[i, i]) > 1e-9:
            v[:, i] *= np.conj(v[i, i])/abs(v[i, i])
    M = v.conj().T @ Mbare @ v
    return e, M, v

if __name__ == '__main__':
    for name, model in models.items():
        e, M, v = setup_phase_fixed(model)
        print(name, "carrier", float(np.mean([abs(e[8]-e[10]), abs(e[9]-e[11])])),
              "M[8,10]", M[8, 10], "M[9,11]", M[9, 11],
              "bare min", float(np.min(np.abs(np.diag(v))**2)))