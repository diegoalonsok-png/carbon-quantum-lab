#!/usr/bin/env python3
"""Three predictive engines, reformulated: two-qubit sensor, ring, 3D grid (MODEL only, 0 prototypes).

Common physics: secular dipolar coupling between NV electron spins with their real axes,
  J = D0/r^3 [n1.n2 - 3 (n1.r)(n2.r)],  D0 = 52.07 MHz nm^3,
where n1, n2 are NV axes (one of the four <111> classes, fixed by the crystal and by fabrication) and r the pair
vector. The angle in this formula is NOT set by the external field: at 2-3 mT the NV axis is fixed by the 2.87 GHz
zero-field splitting. Couplings are switched in practice by detuning and selective dynamical decoupling.
CZ time: t = 1/(2|J|). Dephasing: per-qubit coherence exp(-(t/T2)^p), p = 1 (conservative) or p = 3 (Hahn, 13C bath).
Outputs: validation/results/proposals/plate-{sensor,ring,grid}.{svg,png} and three-engines.json. Seed 20261203."""
import json, math, pathlib, itertools, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT = pathlib.Path(__file__).resolve().parents[1] / 'results' / 'proposals'; OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'svg.fonttype': 'none', 'svg.hashsalt': 'cql'})
NAVY, ORANGE, TEAL, GREY, RED, PURPLE = '#1f3a5f', '#c46a1b', '#1b7f79', '#8a8f98', '#b2182b', '#6a3d9a'
D0 = 52.07; A_DIAMOND = 0.3567  # nm
AX = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)
rng = np.random.default_rng(20261203); res = {}

def J_kHz(n1, n2, rvec):
    r = np.linalg.norm(rvec); rh = rvec / r
    return D0 / r ** 3 * (n1 @ n2 - 3 * (n1 @ rh) * (n2 @ rh)) * 1e3

def save(fig, name):
    fig.tight_layout(); [fig.savefig(OUT / f'{name}.{e}', dpi=150, facecolor='white') for e in ('svg', 'png')]; plt.close(fig)

# ======================= Engine A: two-qubit sensor
z = AX[0]; perp = np.cross(z, [1, -1, 0]); perp /= np.linalg.norm(perp)
cases = {'same axes, collinear (θ = 0)': (AX[0], AX[0], z), 'same axes, perpendicular (θ = 90°)': (AX[0], AX[0], perp),
         'same axes, magic angle (θ = 54.7°)': (AX[0], AX[0], math.cos(math.acos(1 / math.sqrt(3))) * z + math.sin(math.acos(1 / math.sqrt(3))) * perp),
         'mixed axes, vertical pair': (AX[0], AX[1], z)}
rs = np.linspace(6, 30, 200)
resA = {}
for k, (a, b, u) in cases.items():
    resA[k] = {f'{r} nm': round(float(J_kHz(a, b, r * u)), 2) for r in (7.5, 10, 15, 20)}
def F_cz(Jk, T2_us, p=1.0):
    t = 1e3 / (2 * abs(Jk)) if abs(Jk) > 1e-9 else np.inf
    c = math.exp(-(t / T2_us) ** p) if np.isfinite(t) else 0.0
    return ((4 * ((1 + c) / 2) ** 2) + 1) / 5
resA['F_CZ_collinear'] = {f'r={r} nm, T2={T2} us': round(F_cz(J_kHz(AX[0], AX[0], r * z), T2), 3) for r in (10, 20) for T2 in (300, 650)}
resA['lattice_constants_between_NVs_at_20nm'] = round(20 / A_DIAMOND, 1)
res['sensor'] = resA
fig, ax = plt.subplots(1, 3, figsize=(11, 3.3))
ax[0].set_xlim(-14, 14); ax[0].set_ylim(-7, 7); ax[0].set_aspect('equal')
xs = np.arange(-14, 14, A_DIAMOND * 4)
for x in xs: ax[0].axvline(x, color='#e5e7eb', lw=.3)
for p_, lab in ((-10, 'NV₁'), (10, 'NV₂')):
    ax[0].add_patch(plt.Circle((p_, 0), .6, color=TEAL, ec='k', lw=.5, zorder=3)); ax[0].text(p_, 1.4, lab, ha='center', fontsize=8)
ax[0].annotate('', xy=(9.2, -1.5), xytext=(-9.2, -1.5), arrowprops=dict(arrowstyle='<->', lw=.7)); ax[0].text(0, -2.9, '20 nm = 56 lattice constants', ha='center', fontsize=7.5)
ax[0].set_xlabel('nm (grey lines every 4 cubic cells)'); ax[0].set_yticks([]); ax[0].set_title('(a) two NVs to scale', loc='left', fontsize=9)
for (k, (a, b, u)), c in zip(cases.items(), (NAVY, ORANGE, GREY, TEAL)):
    ax[1].plot(rs, [abs(J_kHz(a, b, r * u)) for r in rs], color=c, label=k)
ax[1].set_yscale('log'); ax[1].set_ylim(.5, 600); ax[1].axhline(45, color=RED, ls=':', lw=.7); ax[1].text(29.5, 50, '45 kHz', ha='right', fontsize=7, color=RED)
ax[1].set_xlabel('distance r (nm)'); ax[1].set_ylabel('|J| (kHz)'); ax[1].legend(frameon=False, fontsize=6.6, loc='upper right'); ax[1].set_title('(b) coupling with real NV axes', loc='left', fontsize=9)
for T2, ls in ((300, '--'), (650, '-')):
    ax[2].plot(rs, [F_cz(J_kHz(AX[0], AX[0], r * z), T2) for r in rs], color=NAVY, ls=ls, label=f'collinear, T₂ = {T2/1000:.2f} ms')
    ax[2].plot(rs, [F_cz(J_kHz(AX[0], AX[1], r * z), T2) for r in rs], color=TEAL, ls=ls, label=f'mixed axes, T₂ = {T2/1000:.2f} ms')
ax[2].axhline(.8, color=RED, ls=':', lw=.7); ax[2].set_ylim(.5, 1.01); ax[2].set_xlabel('distance r (nm)'); ax[2].set_ylabel('CZ fidelity (dephasing only)')
ax[2].legend(frameon=False, fontsize=6.6); ax[2].set_title('(c) gate fidelity, t = 1/(2J)', loc='left', fontsize=9)
save(fig, 'plate-sensor')

# ======================= Engine B: ring — GHZ versus independent sensors under dephasing
def best_gain(N, p, T2=1.0):
    t = np.linspace(1e-3, 3, 30000) * T2
    # phase sensitivity per sqrt(total time): independent: 1/(sqrt(N) * t^{1/2} * exp(-(t/T2)^p)); GHZ: 1/(N * t^{1/2} * exp(-N (t/T2)^p))
    ind = np.max(np.sqrt(N) * np.sqrt(t) * np.exp(-(t / T2) ** p))
    ghz = np.max(N * np.sqrt(t) * np.exp(-N * (t / T2) ** p))
    return ghz / ind
Ns = np.arange(2, 33)
res['ring'] = {'gain_GHZ_over_independent': {f'N={n}': {'p=1': round(best_gain(n, 1), 2), 'p=3': round(best_gain(n, 3), 2)} for n in (4, 8, 16, 32)}}
def F_ghz(n, Fg, T2_us, tCZ_us):
    return Fg ** (n - 1) * 0.5 * (1 + math.exp(-n * ((n - 1) * tCZ_us / 2) / T2_us))
tcz_ring = 1e3 / (2 * D0 / 15 ** 3 * 1e3)
res['ring']['GHZ_fidelity_d15'] = {f'N={n}': round(F_ghz(n, .99, 650, tcz_ring), 3) for n in (4, 8, 12, 16)}
fig, ax = plt.subplots(1, 3, figsize=(11, 3.3))
for N_, c in ((8, TEAL),):
    d = 19.1; R = d / (2 * math.sin(math.pi / N_)); th = np.linspace(0, 2 * math.pi, 200)
    ax[0].plot(R * np.cos(th), R * np.sin(th), color=GREY, lw=.6); ang = 2 * math.pi * np.arange(N_) / N_
    ax[0].scatter(R * np.cos(ang), R * np.sin(ang), s=70, c=c, ec='k', zorder=3)
    for i, a in enumerate(ang): ax[0].text(.72 * R * math.cos(a), .72 * R * math.sin(a), f'NV{i+1}', ha='center', va='center', fontsize=6.5)
    ax[0].set_title(f'(a) 8 NVs, diameter 50 nm, d = {d:.1f} nm', loc='left', fontsize=9)
ax[0].set_aspect('equal'); ax[0].set_xlabel('nm')
ax[1].plot(Ns, [F_ghz(n, .99, 650, tcz_ring) for n in Ns], color=NAVY, label='F_gate 0.99, T₂ 0.65 ms')
ax[1].plot(Ns, [F_ghz(n, .95, 300, tcz_ring) for n in Ns], color=ORANGE, label='F_gate 0.95, T₂ 0.30 ms')
ax[1].axhline(.5, color=RED, ls=':', lw=.7); ax[1].set_xlabel('N (NVs in the ring)'); ax[1].set_ylabel('GHZ fidelity after preparation'); ax[1].set_ylim(0, 1)
ax[1].legend(frameon=False, fontsize=7); ax[1].set_title('(b) GHZ preparation, d = 15 nm', loc='left', fontsize=9)
ax[2].plot(Ns, [best_gain(n, 1) for n in Ns], color=GREY, label='Markovian dephasing (p = 1)')
ax[2].plot(Ns, [best_gain(n, 3) for n in Ns], color=NAVY, label='Hahn-type decay (p = 3)')
ax[2].plot(Ns, np.sqrt(Ns), color=ORANGE, ls='--', label='ideal Heisenberg gain √N')
ax[2].set_xlabel('N'); ax[2].set_ylabel('optimal GHZ gain over N independent NVs'); ax[2].legend(frameon=False, fontsize=7); ax[2].set_title('(c) does entanglement help the sensor?', loc='left', fontsize=9)
save(fig, 'plate-ring')

# ======================= Engine C: 3D grid with real NV axes, spectator cross-talk
def grid(nx, ny, nz, a):
    return np.array([[i * a, j * a, k * a] for k in range(nz) for j in range(ny) for i in range(nx)], float)
a = 20.0
P = grid(4, 4, 2, a); n = len(P); cls = rng.integers(0, 4, n)
Jm = np.zeros((n, n))
for i, j in itertools.combinations(range(n), 2):
    Jm[i, j] = Jm[j, i] = J_kHz(AX[cls[i]], AX[cls[j]], P[j] - P[i])
res['grid'] = {'sites': n, 'pitch_nm': a, 'max_abs_J_kHz': round(float(np.abs(Jm).max()), 2), 'median_nn_abs_J_kHz': round(float(np.median(np.abs(Jm[np.abs(Jm) > 0][np.abs(Jm[np.abs(Jm) > 0]) > 1]))), 2)}
def spectator_error(layers, pitch=20.0, trials=300, suppress=0.0):
    errs = []
    for _ in range(trials):
        Q = grid(4, 4, layers, pitch); m = len(Q); c = rng.integers(0, 4, m)
        i = 5 + 16 * (layers // 2); j = i + 1  # target pair in the middle layer
        Jt = J_kHz(AX[c[i]], AX[c[j]], Q[j] - Q[i])
        if abs(Jt) < 1: continue
        t = 1e3 / (2 * abs(Jt))
        e = 0.0
        for s in range(m):
            if s in (i, j): continue
            for q in (i, j):
                phi = 2 * math.pi * abs(J_kHz(AX[c[q]], AX[c[s]], Q[s] - Q[q])) * 1e-3 * t * (1 - suppress)
                e += math.sin(phi / 2) ** 2 / 2
        errs.append(min(e, 1))
    return float(np.median(errs))
L = [1, 2, 3, 4, 5, 6]
e0 = [spectator_error(l) for l in L]; e1 = [spectator_error(l, suppress=0.99) for l in L]
res['grid']['spectator_infidelity_median'] = {f'{l} layers': {'no decoupling': round(x, 3), 'selective decoupling (99 % suppression)': round(y, 5)} for l, x, y in zip(L, e0, e1)}
fig = plt.figure(figsize=(11, 3.4))
ax0 = fig.add_subplot(1, 3, 1, projection='3d')
cols = [NAVY, ORANGE, TEAL, PURPLE]
ax0.scatter(P[:, 0], P[:, 1], P[:, 2], c=[cols[k] for k in cls], s=22, depthshade=False)
ax0.set_xlabel('x (nm)', fontsize=7); ax0.set_ylabel('y (nm)', fontsize=7); ax0.set_zlabel('z (nm)', fontsize=7); ax0.tick_params(labelsize=6)
ax0.set_title('(a) 4 × 4 × 2 grid, pitch 20 nm;\ncolour = NV orientation class', loc='left', fontsize=8.5)
ax1 = fig.add_subplot(1, 3, 2); im = ax1.imshow(np.abs(Jm), cmap='viridis', vmin=0, vmax=8)
fig.colorbar(im, ax=ax1, fraction=.046, label='|J| (kHz)'); ax1.set_xlabel('site j'); ax1.set_ylabel('site i'); ax1.set_title('(b) coupling matrix with real axes', loc='left', fontsize=9)
ax2 = fig.add_subplot(1, 3, 3)
ax2.semilogy(L, e0, 'o-', color=RED, label='no decoupling'); ax2.semilogy(L, e1, 's-', color=NAVY, label='selective decoupling of spectators (99 %)')
ax2.set_xlabel('layers'); ax2.set_ylabel('spectator infidelity per CZ (median)'); ax2.legend(frameon=False, fontsize=7); ax2.set_title('(c) cross-talk from all other sites', loc='left', fontsize=9)
save(fig, 'plate-grid')
(OUT / 'three-engines.json').write_text(json.dumps(res, indent=1, ensure_ascii=False))
print(json.dumps(res, indent=1, ensure_ascii=False))
