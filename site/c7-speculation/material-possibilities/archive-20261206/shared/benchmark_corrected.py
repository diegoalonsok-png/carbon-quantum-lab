"""C7 Material Competition Alpha 02 -- CORRECTED benchmark (MODEL ONLY, TRL2).

Fixes relative to benchmark.py (Alpha 02):
- No torch: NumPy + SciPy.
- Analytic trace also computed by explicit 4x4 Kraus propagation (expm) and compared.
- Local phase correction explicit: C = Rz(phi) applied as C U C (two Rz),
  phi from noiseless inactive branch. Cost/duration/error of the two Rz are
  NOT included (reported as idealisation), phi is reported.
- Gap is NOT assumed to be |Azz|: dressed_frequencies() diagonalises the full
  S=1 + I=1/2 Hamiltonian and returns dressed conditional frequencies.
- RWA is NOT assumed: carrier must be supplied; w/carrier and Bloch-Siegert
  shift w^2/(4*carrier) are reported. Without B and carrier, RWA is UNCHECKABLE.
- T2 and sigma are ASSUMED inputs, never material properties.
- Drive selection evaluated on HELD-OUT noise (fresh seeds).
- Grid edge flagged: original grid caps drive at 1.0 MHz, optimum for PL6 sits
  on that edge. Extending the grid moves the optimum.
- Bell-state fidelity (0.89, Hu et al.) is NEVER used as gate fidelity.
- Full S=1 + two nuclear spins Hamiltonian builder provided.

Unexecuted work (reported as such):
- Original torch execution NOT run here (torch not installed). Reproduction uses
  NumPy RNG; medians agree to <5e-06, drives agree exactly.
- No lab measurement, no device, no pulse shaping, no counter-rotating-term
  propagation, no same-sample measurement of T2_gate, sigma, A tensors and
  Bell fidelity on one defect.
"""
import numpy as np
from scipy.linalg import expm

X = np.array([[0, 1], [1, 0]], dtype=complex)
Z = np.diag([1., -1.]).astype(complex)
I2 = np.eye(2, dtype=complex)

Sz1 = np.diag([1., 0., -1.])
Sx1 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex) / np.sqrt(2)
Sy1 = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex) / np.sqrt(2)
Svec = [Sx1, Sy1, Sz1]
Ivec_half = [0.5 * X, 0.5 * np.array([[0, -1j], [1j, 0]], dtype=complex), 0.5 * Z]


def dressed_frequencies(B_T, D_MHz, E_MHz, A_MHz, gamma_e_MHz_per_T, gamma_n_MHz_per_T):
    """Dressed nuclear frequencies from full S=1 + I=1/2 Hamiltonian.
    Convention: H/h = D Sz^2 + E(Sx^2-Sy^2) + gamma_e B Sz + (-gamma_n B Iz) + S.A.I
    (B along z). gamma_n signed: 15N -4.317, 13C +10.708 MHz/T.
    """
    H = np.zeros((6, 6), dtype=complex)
    H += D_MHz * np.kron(Sz1 @ Sz1, I2)
    H += E_MHz * np.kron(Sx1 @ Sx1 - Sy1 @ Sy1, I2)
    H += gamma_e_MHz_per_T * B_T * np.kron(Sz1, I2)
    H += np.kron(np.eye(3), -gamma_n_MHz_per_T * B_T * Ivec_half[2])
    A = np.asarray(A_MHz, float)
    for a in range(3):
        for b in range(3):
            if A[a, b] != 0:
                H += A[a, b] * np.kron(Svec[a], Ivec_half[b])
    vals, vecs = np.linalg.eigh(H)
    out = {}
    for ms, idx in [(1, 0), (0, 1), (-1, 2)]:
        w = [float(np.sum(np.abs(vecs[:, k].reshape(3, 2)[idx, :]) ** 2)) for k in range(6)]
        order = np.argsort(w)[::-1][:2]
        out[f"f_ms_{ms}_MHz"] = abs(float(vals[order[0]] - vals[order[1]]))
        out[f"weight_ms_{ms}"] = [w[order[0]], w[order[1]]]
    out["gap_dressed_MHz"] = out["f_ms_-1_MHz"] - out["f_ms_0_MHz"]
    return out


def build_full_hamiltonian(B_vec_T, D_MHz, E_MHz, gamma_e_MHz_per_T, nuclei):
    """Full S=1 + N nuclear spins Hamiltonian (proposal, not a fit).
    B_vec_T: (Bx,By,Bz) Tesla in defect frame (z = defect axis).
    nuclei: list of {I, gamma_n_MHz_per_T (signed), A_MHz (3x3), Q_MHz (or None)}.
    Dimension = 3 * prod(2I+1). For two I=1/2 nuclei, dim=12.
    Nuclear-nuclear dipolar J is NOT included: no same-sample J is available
    for NV or PL6, so it is UNKNOWN and must be passed explicitly if measured.
    """
    def spin_ops(I):
        dim = int(2 * I + 1)
        m = np.arange(I, -I - 1, -1)
        Sz = np.diag(m).astype(complex)
        Sp = np.zeros((dim, dim), dtype=complex)
        for i in range(dim - 1):
            Sp[i, i + 1] = np.sqrt(I * (I + 1) - m[i] * (m[i] - 1))
        Sx = (Sp + Sp.conj().T) / 2
        Sy = (Sp - Sp.conj().T) / (2j)
        return [Sx, Sy, Sz], dim

    e_ops, e_dim = spin_ops(1.0)
    n_ops_list = []
    n_dims = []
    for nuc in nuclei:
        ops, d = spin_ops(nuc["I"])
        n_ops_list.append(ops)
        n_dims.append(d)
    dims = [e_dim] + n_dims
    total = int(np.prod(dims))

    def kron_all(ops):
        out = ops[0]
        for o in ops[1:]:
            out = np.kron(out, o)
        return out

    def embed(pos, op):
        ops = [np.eye(d, dtype=complex) for d in dims]
        ops[pos] = op
        return kron_all(ops)

    H = np.zeros((total, total), dtype=complex)
    H += D_MHz * (embed(0, e_ops[2]) @ embed(0, e_ops[2]))
    H += E_MHz * (embed(0, e_ops[0]) @ embed(0, e_ops[0]) - embed(0, e_ops[1]) @ embed(0, e_ops[1]))
    for a in range(3):
        H += gamma_e_MHz_per_T * B_vec_T[a] * embed(0, e_ops[a])
    for k, nuc in enumerate(nuclei):
        pos = 1 + k
        for a in range(3):
            H += (-nuc["gamma_n_MHz_per_T"] * B_vec_T[a]) * embed(pos, n_ops_list[k][a])
        A = np.asarray(nuc["A_MHz"], float)
        for a in range(3):
            for b in range(3):
                if A[a, b] != 0:
                    H += A[a, b] * (embed(0, e_ops[a]) @ embed(pos, n_ops_list[k][b]))
        if nuc.get("Q_MHz") is not None and nuc["I"] >= 1:
            Q = np.asarray(nuc["Q_MHz"], float)
            for a in range(3):
                for b in range(3):
                    if Q[a, b] != 0:
                        H += Q[a, b] * (embed(pos, n_ops_list[k][a]) @ embed(pos, n_ops_list[k][b]))
    return H, total, dims


def kraus_fidelity_4x4(gap_MHz, w_MHz, d_MHz, T2_us):
    """Explicit 4x4 unitary + phase-flip Kraus fidelity for two-branch model.
    Returns (F_kraus, F_analytic, a, b, phi)."""
    tau = 1 / (2 * w_MHz)
    s = expm(-1j * np.pi * tau * (w_MHz * X + gap_MHz * Z))
    phi = float(np.angle(s[0, 0]))
    C = np.diag(np.exp(np.array([-1j, 1j]) * phi / 2))
    U0 = expm(-1j * np.pi * tau * (w_MHz * X + (gap_MHz + d_MHz) * Z))
    U1 = expm(-1j * np.pi * tau * (w_MHz * X + d_MHz * Z))
    u0 = C @ U0 @ C
    u1 = 1j * C @ U1 @ C
    U = np.block([[u0, np.zeros((2, 2))], [np.zeros((2, 2)), u1]])
    V = np.block([[I2, np.zeros((2, 2))], [np.zeros((2, 2)), X]])
    l = np.exp(-tau / T2_us)
    P = np.kron(Z, I2)
    F = (4 + sum(abs(np.trace(V.conj().T @ K @ U)) ** 2 for K in [np.sqrt((1 + l) / 2) * np.eye(4), np.sqrt((1 - l) / 2) * P])) / 20
    a = float(np.trace(u0).real)
    b = float(np.trace(X @ u1).real)
    F_analytic = (4 + a * a + b * b + 2 * l * a * b) / 20
    return float(F), float(F_analytic), a, b, phi


def run_corrected(gap_MHz, T2_us, sigma_MHz, seed, Rgrid=None, held_out_seeds=None):
    """Two-branch RF model with NumPy RNG, p05 on train + held-out evaluation."""
    if Rgrid is None:
        Rgrid = np.logspace(-2, 0, 121)
        grid_note = "Original grid 0.01-1.0 MHz; optimum on edge is a grid artefact."
    else:
        grid_note = "Extended grid supplied."
    R = Rgrid[:, None]
    dur = 1 / (2 * R)
    rng = np.random.default_rng(seed)
    n = rng.standard_normal((1, 2048)) * sigma_MHz

    def block(d):
        q = np.sqrt(R ** 2 + d ** 2)
        a = np.pi * q * dur
        return np.cos(a) - 1j * d / q * np.sin(a), R / q * np.sin(a)

    a0, _ = block(np.full_like(R, gap_MHz))
    phase = np.angle(a0)
    a, _b = block(gap_MHz + n)
    _, c = block(n)
    tr0 = 2 * (a * np.exp(-1j * phase)).real
    tr1 = 2 * c
    lam = np.exp(-dur / T2_us)
    F = (tr0 ** 2 + tr1 ** 2 + 2 * lam * tr0 * tr1 + 4) / 20
    p = np.quantile(F, 0.05, axis=1)
    i = int(np.argmax(p))
    drive = float(R[i, 0])
    tau = float(dur[i, 0])
    held = []
    if held_out_seeds:
        for hs in held_out_seeds:
            rng2 = np.random.default_rng(hs)
            nh = rng2.standard_normal(2048) * sigma_MHz
            q0 = np.sqrt(drive ** 2 + gap_MHz ** 2)
            a0p = np.pi * q0 * tau
            phi0 = float(np.angle(np.cos(a0p) - 1j * gap_MHz / q0 * np.sin(a0p)))
            q = np.sqrt(drive ** 2 + (gap_MHz + nh) ** 2)
            ap = np.pi * q * tau
            U00 = np.cos(ap) - 1j * (gap_MHz + nh) / q * np.sin(ap)
            tr0h = 2 * (U00 * np.exp(-1j * phi0)).real
            q1 = np.sqrt(drive ** 2 + nh ** 2)
            a1 = np.pi * q1 * tau
            tr1h = 2 * (drive / q1 * np.sin(a1))
            lamh = np.exp(-tau / T2_us)
            Fh = (tr0h ** 2 + tr1h ** 2 + 2 * lamh * tr0h * tr1h + 4) / 20
            held.append(float(np.quantile(Fh, 0.05)))
    return dict(gap_MHz=gap_MHz, T2_gate_assumed_us=T2_us, noise_sigma_assumed_MHz=sigma_MHz,
                seed=seed, drive_MHz=drive, duration_us=tau, Favg_p05=float(p[i]),
                Favg_p05_held_out_median=float(np.median(held)) if held else None,
                Favg_p05_held_out_min=float(np.min(held)) if held else None,
                on_grid_edge=bool(i == len(Rgrid) - 1 or i == 0), grid_note=grid_note,
                phi_rad=float(phase[i, 0]))


if __name__ == "__main__":
    for name, gap in [("NV-15N", 3.03), ("PL6-13C", 56.5)]:
        r = run_corrected(gap, 30, 0.005, 715, held_out_seeds=[2000, 2001, 2002])
        print(name, r)
    for label, args in [("NV B=20mT", (0.02, 2870, 0, np.diag([3.65, 3.65, 3.03]), 28024.95164, -4.317266)),
                        ("PL6 B=20mT", (0.02, 1340.4, 6.95, np.diag([93.1, 93.1, 56.5]), 28024.95164, 10.708))]:
        print(label, dressed_frequencies(*args))