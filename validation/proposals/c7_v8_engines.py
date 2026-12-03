#!/usr/bin/env python3
"""C7 v8 engines: Sensor, Ring, Grid and Serigraphy (masked parallel implantation), with build statistics.

MODEL only. 0 prototypes. Diego A. Kurilo, Carbon Quantum Lab, 2026. License CC BY 4.0.
Requires numpy and matplotlib. Seed 20261203. Run:  python c7_v8_engines.py [outdir]

Physics common to all engines (secular dipolar coupling between NV electron spins with their real axes):
    J = D0 / r^3 [ n1.n2 - 3 (n1.r)(n2.r) ],   D0 = 52.07 MHz nm^3,   t_CZ = 1 / (2|J|).
n1, n2 are NV axes (one of the four <111> classes). They are fixed by the crystal and by fabrication. A field of
2-3 mT does NOT rotate them (zero-field splitting 2.87 GHz, about 100 mT), so rotating B is NOT a switch.
Couplings are switched by detuning (orientation class, 15N nuclear state, local gradients) and by selective
dynamical decoupling. Two NVs with the same axis and the same frequency exchange excitations (flip-flop):
a CZ needs a detuning of at least about 1 MHz (full 9x9 Hamiltonian in the v7 engine "Compuerta").

Corrections with respect to the v8 draft (see README):
  * no ON/OFF by rotating B; ring and grid couplings use the real bond geometry;
  * multi-site devices need every site good: P(device) = p_site^k (not the per-site pair yield 0.014);
  * site counts are given for P >= 0.9 (binomial), not only as means;
  * the serigraphy engine is a physical model (Poisson occupancy, aperture + straggle, mask-thickness depth shift),
    not a heuristic; aperture DIAMETER does not set depth, mask THICKNESS (or ion energy) does.
"""
import json, math, sys, pathlib, itertools
import numpy as np

D0 = 52.07            # MHz nm^3
AX = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)
rng = np.random.default_rng(20261203)


def J_kHz(n1, n2, rvec):
    r = np.linalg.norm(rvec); u = rvec / r
    return D0 / r ** 3 * (n1 @ n2 - 3 * (n1 @ u) * (n2 @ u)) * 1e3


def t_cz_us(J):
    return 1e3 / (2 * abs(J)) if abs(J) > 1e-12 else math.inf


def F_cz(J, T2_us, p=1.0):
    """Average CZ fidelity with independent dephasing only, exp(-(t/T2)^p) per qubit (p=1 conservative)."""
    t = t_cz_us(J)
    if not math.isfinite(t):
        return 0.0
    c = math.exp(-(t / T2_us) ** p)
    return (4 * ((1 + c) / 2) ** 2 + 1) / 5


def sites_for(prob, k_good, target=0.9, nmax=10 ** 8):
    """Smallest n such that P(Binomial(n, prob) >= k_good) >= target (normal approx. beyond 2e5)."""
    from math import lgamma, log, exp
    def tail(n):
        if n > 200000:
            mu, sd = n * prob, math.sqrt(n * prob * (1 - prob))
            return 0.5 * math.erfc((k_good - 0.5 - mu) / (sd * math.sqrt(2)))
        s = 0.0
        for i in range(k_good):
            s += exp(lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1) + i * log(prob) + (n - i) * log1m(prob))
        return 1 - s
    def log1m(x):
        return math.log1p(-x)
    lo, hi = k_good, k_good
    while tail(hi) < target:
        hi *= 2
        if hi > nmax:
            return math.inf
    while lo < hi:
        mid = (lo + hi) // 2
        if tail(mid) >= target: hi = mid
        else: lo = mid + 1
    return lo


def attempts_for_one(p_dev, target=0.9):
    return math.inf if p_dev <= 0 else math.ceil(math.log(1 - target) / math.log1p(-p_dev))


res = {}
z = AX[0]
perp = np.cross(z, [1, -1, 0]); perp /= np.linalg.norm(perp)

# ---------------- Engine 1: two-qubit sensor -------------------------------------------------------------
sens = {}
for r in (7.5, 10.0, 13.2, 15.0, 20.0):
    Jc = J_kHz(z, z, r * z); Jm = J_kHz(AX[0], AX[1], r * z)
    sens[f'{r} nm'] = {'same_axis_collinear_kHz': round(Jc, 2), 'tCZ_us': round(t_cz_us(Jc), 2),
                       'mixed_axes_vertical_kHz_secular': round(Jm, 2),
                       'F_CZ_collinear_T2_0.65ms': round(F_cz(Jc, 650), 3),
                       'F_CZ_mixed_T2_0.65ms': round(F_cz(Jm, 650), 3)}
sens['r_max_nm_for_J>=45kHz_collinear'] = round((2 * D0 / 0.045) ** (1 / 3), 2)
sens['magic_angle_J_kHz'] = round(J_kHz(z, z, 10 * (math.cos(math.acos(1 / math.sqrt(3))) * z + math.sin(math.acos(1 / math.sqrt(3))) * perp)), 6)
sens['note'] = ('Same-axis collinear pairs need >= ~1 MHz detuning for a CZ (otherwise flip-flop, F = 0.40 in the v7 '
                'full Hamiltonian). Mixed-axis pairs: full Hamiltonian gives 69/63/50 kHz at 2/3/5 mT for the 82 kHz '
                'secular case (r = 7.5 nm). The magic angle is a FABRICATION choice of the pair vector, not a field setting.')
res['sensor'] = sens


# ---------------- Engine 2: ring (planar, in the (111) plane) -------------------------------------------
def ring_points(N, d):
    R = d / (2 * math.sin(math.pi / N)); a = 2 * math.pi * np.arange(N) / N
    e1 = perp; e2 = np.cross(z, e1)  # plane normal = [111] = z
    return np.array([R * (math.cos(t) * e1 + math.sin(t) * e2) for t in a])


ring = {}
for N, d in ((4, 15.0), (8, 19.1)):
    P = ring_points(N, d)
    nn_aligned = [J_kHz(z, z, P[(i + 1) % N] - P[i]) for i in range(N)]
    rand = []
    for _ in range(4000):
        c = rng.integers(0, 4, N)
        rand.append([J_kHz(AX[c[i]], AX[c[(i + 1) % N]], P[(i + 1) % N] - P[i]) for i in range(N)])
    rand = np.abs(np.array(rand))
    ring[f'N={N}, d={d} nm'] = {
        'NV_axes_along_[111]_normal_to_plane_nn_J_kHz': [round(x, 2) for x in nn_aligned],
        'random_orientation_nn_|J|_kHz_median': round(float(np.median(rand)), 2),
        'random_orientation_fraction_bonds_|J|<1kHz': round(float(np.mean(rand < 1)), 3),
        'all_bonds_at_theta0_possible': False}
in_plane = [J_kHz(perp, perp, ring_points(8, 19.1)[(i + 1) % 8] - ring_points(8, 19.1)[i]) for i in range(8)]
ring['N=8 axes in plane (counter-example)_nn_J_kHz'] = [round(x, 2) for x in in_plane]
ring['note'] = ('A planar ring cannot have theta = 0 on every bond. With NV axes along [111] normal to a (111) ring, all '
                'bonds have theta = 90 deg and J = +D0/d^3 (uniform, XY exchange). Switching is by detuning/decoupling.')
res['ring'] = ring

# ---------------- Engine 3: 4x4x2 grid ------------------------------------------------------------------
G = np.array([[i * 20.0, j * 20.0, k * 20.0] for k in range(2) for j in range(4) for i in range(4)])
cls = rng.integers(0, 4, len(G))
Jm = np.zeros((len(G), len(G)))
for i, j in itertools.combinations(range(len(G)), 2):
    Jm[i, j] = Jm[j, i] = J_kHz(AX[cls[i]], AX[cls[j]], G[j] - G[i])
nz = np.abs(Jm[np.triu_indices(len(G), 1)])
res['grid'] = {'sites': len(G), 'pitch_nm': 20, 'max_|J|_kHz': round(float(nz.max()), 2),
               'median_|J|_nearest_neighbours_kHz': round(float(np.median(np.abs([Jm[i, j] for i, j in itertools.combinations(range(len(G)), 2) if abs(np.linalg.norm(G[i] - G[j]) - 20) < 1e-6]))), 2),
               'spectator_infidelity_per_CZ': 'see v7.1 three_engines.py: ~0.1-1 without decoupling, ~1e-3 with 99% selective decoupling',
               'confocal_spot_300nm_contains_sites_per_layer': int((300 / 20) ** 2)}

# ---------------- Engine 4: serigraphy = masked parallel implantation --------------------------------
# Poisson occupancy: n_NV per aperture ~ Poisson(m), m = dose x aperture area x conversion. P(exactly one) <= 1/e.
ser = {}
m = np.linspace(0.05, 3, 300); p1 = m * np.exp(-m)
ser['max_P_single_NV_per_aperture'] = round(float(p1.max()), 4)
ser['optimal_mean_NV_per_aperture'] = round(float(m[p1.argmax()]), 2)
# after charge pre-selection (0.97) and coherence filter (0.7), as in the v7 yield chain
p_site_best = float(p1.max()) * 0.97 * 0.7
ser['p_site_single_good_NV_best_case'] = round(p_site_best, 3)
ser['good_sites_from_500_apertures_mean_best_case'] = round(500 * p_site_best, 1)
# lateral: uniform disk of diameter D (per-axis sigma = D/4) convolved with ion lateral straggle (ASSUMED 2-4 nm)
lat = {}
for D in (10, 20, 30, 80):
    for s in (2.0, 4.0):
        lat[f'D={D} nm, straggle={s} nm'] = round(math.hypot(D / 4, s), 2)
ser['lateral_sigma_per_axis_nm'] = lat
# depth: mask thickness step dt shifts depth by ~ (stopping-power ratio) x dt; ratio ASSUMED 0.5-0.7 (silica/PMMA vs diamond)
dep = {}
for dt in (5, 10, 20):
    for ratio in (0.5, 0.7):
        dz = ratio * dt
        for sz in (1.5, 3.0):
            dep[f'dt={dt} nm, ratio={ratio}, sigma_z={sz} nm'] = {'dz_nm': round(dz, 1), 'resolved_by_SIMS(dz>FWHM)': bool(dz > 2.355 * sz)}
ser['two_thickness_mask_depth_shift'] = dep
ser['note'] = ('Aperture diameter does not change ion energy and therefore does not set depth; a two-thickness mask or '
               'two implant energies do. Single-NV occupancy per aperture is Poisson-limited to 1/e = 0.368, so 500 '
               'apertures give at most ~184 single NVs (~125 after charge and T2 filters), not 500.')
res['serigraphy'] = ser

# ---------------- Build statistics (scalability) -------------------------------------------------------
build = {}
p_pair = 0.014
build['pair_route_M'] = {'p_per_site': p_pair, 'sites_P0.9_ge1': sites_for(p_pair, 1), 'sites_P0.9_ge10': sites_for(p_pair, 10),
                         'mean_pairs_730_sites': round(730 * p_pair, 2)}
build['C7-64'] = {'sites_P0.9_ge64': sites_for(p_pair, 64), 'mean_4624_sites': round(4624 * p_pair, 1)}
for name, k in (('ring_4', 4), ('ring_8', 8), ('grid_4x4x2', 32)):
    d = {}
    for p in (0.05, 0.10, round(p_site_best, 3)):
        pdv = p ** k
        d[f'p_site={p}'] = {'P_device': float(f'{pdv:.3g}'), 'attempts_P0.9_ge1': attempts_for_one(pdv)}
    build[name] = d
res['build'] = build

if __name__ == '__main__':
    out = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else 'c7_v8_outputs'); out.mkdir(parents=True, exist_ok=True)
    (out / 'c7-v8-engines.json').write_text(json.dumps(res, indent=1, ensure_ascii=False, default=str))
    print(json.dumps(res, indent=1, ensure_ascii=False, default=str))
