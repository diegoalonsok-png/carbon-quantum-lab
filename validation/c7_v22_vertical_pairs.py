#!/usr/bin/env python3
"""C7 v2.2 (Zenodo v6) — constructive route with vertical NV pairs: statistics and figures.

Geometry: (111) diamond, 12C epilayer, two nitrogen delta layers (14N lower, 15N upper) separated by 7.5 nm
along [111]; a 200 keV electron beam (20 nm spot) creates vacancies through both layers in one column.

Two routes are compared:
  V1  e-beam + anneal   -> NV orientation random among the four <111> axes (vacancy capture after growth)
  V2  as-grown on (111) -> NV axis along [111] with probability 0.97 (Lesik 2014; Michl 2014: 0.94; Fukui 2014: 0.99)
General secular dipolar coupling for NV axes n1, n2 and pair vector r:
  J = D0 / r^3 * [ n1.n2 - 3 (n1.r^)(n2.r^) ]
Layer positions: Gaussian, FWHM 3.55 nm per layer (SIMS of a delta-doped layer, arXiv:2211.02282).
Everything is MODEL. Run: python3 validation/c7_v22_vertical_pairs.py
"""
import json, math, pathlib
import numpy as np
from scipy import constants as C

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / 'validation' / 'results'
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261203)
N = 1_000_000
g, muB = 2.0028, C.physical_constants['Bohr magneton'][0]
D0 = C.mu_0 / (4 * math.pi) * (g * muB) ** 2 / C.h * 1e27  # Hz nm^3
WIN = (150e3, 400e3)
DZ, FWHM = 7.5, 3.55
SIG_LAYER = FWHM / (2 * math.sqrt(2 * math.log(2)))
AX = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / math.sqrt(3)  # crystal frame
# rotate so that [111] is the z axis (surface normal of a (111) plate)
z = AX[0]; x = np.cross([0, 1, 0], z); x /= np.linalg.norm(x); y = np.cross(z, x)
R = np.vstack([x, y, z]); AXL = AX @ R.T


def couplings(sig_rho, route, p_align=0.97):
    dz = DZ + rng.normal(0, SIG_LAYER, N) - rng.normal(0, SIG_LAYER, N)
    rho = rng.normal(0, sig_rho, (N, 2))
    r = np.column_stack([rho, dz]); d = np.linalg.norm(r, axis=1); rh = r / d[:, None]
    if route == 'V1':
        i1, i2 = rng.integers(0, 4, N), rng.integers(0, 4, N)
    else:
        i1 = np.where(rng.random(N) < p_align, 0, rng.integers(1, 4, N))
        i2 = np.where(rng.random(N) < p_align, 0, rng.integers(1, 4, N))
    n1, n2 = AXL[i1], AXL[i2]
    J = D0 / d ** 3 * (np.sum(n1 * n2, 1) - 3 * np.sum(n1 * rh, 1) * np.sum(n2 * rh, 1))
    return np.abs(J), d, i1 == i2


res = {'D0_MHz_nm3': round(D0 / 1e6, 3), 'layer_sigma_nm': round(SIG_LAYER, 2), 'window_kHz': [150, 400], 'cases': []}
for route in ('V1', 'V2'):
    for s in (2, 5, 10):
        J, d, par = couplings(s, route)
        ok = (J >= WIN[0]) & (J <= WIN[1])
        res['cases'].append({'route': route, 'sigma_lateral_nm': s, 'P_J_window': round(float(ok.mean()), 3),
                             'P_J_window_and_parallel_axes': round(float((ok & par).mean()), 3),
                             'J_median_kHz': round(float(np.median(J)) / 1e3, 1), 'd_median_nm': round(float(np.median(d)), 2)})
# single-NV occupancy of each layer in one column (Poisson, mean lambda per layer)
lam = np.linspace(0.05, 3, 300); p1 = (lam * np.exp(-lam)) ** 2
res['occupancy'] = {'best_lambda': 1.0, 'P_exactly_one_NV_in_each_layer_max': round(float(p1.max()), 3)}
v1 = next(c for c in res['cases'] if c['route'] == 'V1' and c['sigma_lateral_nm'] == 5)
res['V1_cell_yield_estimate'] = {
    'P_occupancy': 0.135, 'P_J_window': v1['P_J_window'], 'P_charge_n_type': 0.95,
    'product': round(0.135 * v1['P_J_window'] * 0.95, 3),
    'note': 'Per irradiated site. One working pair among the first ~10 good sites needs about 1/product sites; the demo array is written with 100-400 sites.'}
res['v5_assumption_for_comparison'] = {'d': '7.5 +/- 4.4 nm, collinear', 'P_J_window': 0.221}
(OUT / 'c7-v22-vertical-pairs.json').write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=1))

# ================================================================ figures
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch, Circle, Ellipse
plt.rcParams.update({'font.family': 'serif', 'font.size': 9, 'svg.fonttype': 'none'})
NAVY, GOLD, RED, BLUE, GREY = '#14365c', '#b08d2a', '#b3261e', '#1f6fb2', '#e9ecef'

# ---- Fig. A: electron-beam stereostructure, cross-section with true vertical scale (nm)
fig, ax = plt.subplots(figsize=(7.6, 5.0))
W = 120
ax.add_patch(Rectangle((-W / 2, -80), W, 80, color='#f1f3f5', lw=0))                 # 12C epilayer + substrate
ax.add_patch(Rectangle((-W / 2, -80), W, 18, color='#dee2e6', lw=0))
ax.text(-W / 2 + 2, -77, '(111) electronic-grade substrate', fontsize=7.5, color='#555')
ax.text(-W / 2 + 2, -58, '$^{12}$C epilayer (99.99 %)', fontsize=7.5, color='#555')
zu, zl = -30.0, -37.5
for zc, lab, col in ((zl, '$^{14}$N δ-layer (lower)', '#6c757d'), (zu, '$^{15}$N δ-layer (upper)', '#495057')):
    ax.add_patch(Rectangle((-W / 2, zc - FWHM / 2), W, FWHM, color=col, alpha=.22, lw=0))
    ax.text(W / 2 + 2, zc, lab + f'\nFWHM {FWHM} nm', va='center', fontsize=7.5)
ax.add_patch(Rectangle((-W / 2, -24), W, 4, color='#cfe2ff', lw=0)); ax.text(W / 2 + 2, -22, 'P-doped n-type layer\n(charge: NV$^-$)', va='center', fontsize=7.5)
ax.plot([-W / 2, W / 2], [0, 0], color='k', lw=1); ax.text(W / 2 + 2, 0, 'O-terminated surface', va='center', fontsize=7.5)
# electron beam: 20 nm spot, slight forward broadening
beam = Polygon([[-10, 40], [10, 40], [10, 0], [12, -45], [-12, -45], [-10, 0]], closed=True, color=BLUE, alpha=.13, lw=0)
ax.add_patch(beam)
for xs in (-6, 0, 6):
    ax.add_patch(FancyArrowPatch((xs, 40), (xs, 4), arrowstyle='-|>', mutation_scale=9, color=BLUE, lw=1))
ax.text(0, 44, '200 keV electron beam, 20 nm spot (one column per cell)', ha='center', fontsize=8, color=BLUE)
# vacancies
vx = rng.normal(0, 6, 40); vz = rng.uniform(-44, -2, 40)
ax.scatter(vx, vz, s=6, marker='s', color='#6f42c1', alpha=.6, zorder=3, label='vacancies (anneal 850 °C → capture)')
# NV pair
p1, p2 = (1.2, zl), (0.0, zu)
for (px, pz), lab in ((p1, 'NV$_1$ ($^{14}$N)'), (p2, 'NV$_2$ ($^{15}$N)')):
    ax.add_patch(Circle((px, pz), 1.4, color=RED, zorder=5))
    ax.add_patch(FancyArrowPatch((px, pz - 4), (px, pz + 4), arrowstyle='-|>', mutation_scale=8, color=RED, lw=1.2, zorder=6))
    ax.text(px + 3.2, pz - .3, lab, fontsize=8, color=RED, va='center', zorder=6)
ax.annotate('', xy=(-16, zu), xytext=(-16, zl), arrowprops=dict(arrowstyle='<->', lw=1, color=NAVY))
ax.text(-17.5, (zu + zl) / 2, 'd = 7.5 nm\n(growth-defined)', ha='right', va='center', fontsize=8, color=NAVY)
ax.text(22, -68, 'NV axes ∥ r ∥ [111]  →  θ = 0,  factor 2\n'
                 'J = 2·52.07 MHz nm³ / (7.5 nm)³ ≈ 247 kHz\n'
                 'Hyperfine labels: $^{14}$N 2.2 MHz, $^{15}$N 3.0 MHz', fontsize=7.8, color=NAVY,
        bbox=dict(boxstyle='round,pad=.4', fc='white', ec=NAVY, lw=.6))
ax.annotate('[111]', xy=(-50, -10), xytext=(-50, -30), arrowprops=dict(arrowstyle='-|>', color='k', lw=1), ha='center', fontsize=8)
ax.set_xlim(-62, 105); ax.set_ylim(-82, 50); ax.set_aspect('equal'); ax.axis('off')
ax.legend(loc='upper left', fontsize=7, frameon=False, bbox_to_anchor=(0.0, 0.80))
ax.set_title('C7 v2.2 — electron-beam stereostructure for one coupled NV pair (cross-section, nm to scale)', fontsize=9.5)
fig.tight_layout(); fig.savefig(OUT / 'fig-c7v22-ebeam-cross-section.svg'); fig.savefig(OUT / 'fig-c7v22-ebeam-cross-section.png', dpi=220); plt.close(fig)

# ---- Fig. B: angular dependence and the tilted-beam variant on (100)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.3), gridspec_kw={'width_ratios': [1.25, 1]})
th = np.linspace(0, 90, 400); f = 1 - 3 * np.cos(np.radians(th)) ** 2
a1.plot(th, np.abs(f) * D0 / 7.5 ** 3 / 1e3, color=NAVY, lw=2)
a1.axhspan(150, 400, color='#d9e6f2', zorder=0)
a1.text(13, 160, 'window 150–400 kHz', fontsize=7, color='#1f4e79')
for t0, lab, yy in ((0, 'θ = 0°\n247 kHz', 262), (54.74, 'magic angle\n54.7°: J = 0', 262), (90, 'θ = 90°\n123 kHz', 262)):
    a1.axvline(t0, color=GOLD, lw=.8, ls='--'); a1.text(t0 + (1 if t0 < 80 else -1), yy, lab, fontsize=7, ha='left' if t0 < 80 else 'right')
a1.set_xlabel('angle θ between pair vector and NV axes (°)'); a1.set_ylabel('|J| at d = 7.5 nm (kHz)')
a1.set_xlim(0, 90); a1.set_ylim(0, 300)
a1.set_title('Dipolar coupling vs angle', fontsize=9)
# tilted beam sketch: (100) plate, beam tilted 54.7 deg so the column runs along [111]
a2.add_patch(Rectangle((-30, -40), 60, 40, color='#f1f3f5', lw=0)); a2.plot([-30, 30], [0, 0], 'k', lw=1)
for zc in (-14, -20.1):
    a2.add_patch(Rectangle((-30, zc - 1.5), 60, 3, color='#6c757d', alpha=.25, lw=0))
al = math.radians(54.74); L = 60
a2.add_patch(FancyArrowPatch((-L * math.sin(al) * .55, L * math.cos(al) * .55), (0, 0), arrowstyle='-|>', mutation_scale=9, color=BLUE, lw=1.4))
a2.plot([0, 26 * math.tan(al) * .55], [0, -26 * .55 / .55 * .55 * 1.0], alpha=0)
xs = np.array([0, 40]) * math.sin(al); zs = -np.array([0, 40]) * math.cos(al)
a2.plot(xs, zs, color=BLUE, lw=6, alpha=.15)
for zc in (-14, -20.1):
    xx = -zc * math.tan(al); a2.add_patch(Circle((xx, zc), 1.3, color=RED, zorder=4))
a2.text(-29, -37, '(100) plate: tilt the beam 54.7°\nso the column follows a ⟨111⟩ axis', fontsize=7.0)
a2.text(14, -36, 'layer spacing 4.33 nm\n→ d = 7.5 nm along ⟨111⟩', fontsize=7, color=NAVY)
a2.set_xlim(-31, 34); a2.set_ylim(-41, 18); a2.set_aspect('equal'); a2.axis('off')
a2.set_title('Angular variant (tilted beam)', fontsize=9)
fig.tight_layout(); fig.savefig(OUT / 'fig-c7v22-angle.svg'); fig.savefig(OUT / 'fig-c7v22-angle.png', dpi=220); plt.close(fig)

# ---- Fig. C: isometric 3D view of a 3 x 3 array of written sites
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
fig = plt.figure(figsize=(7.2, 5.2)); ax = fig.add_subplot(111, projection='3d')
P = 1000.0  # nm site pitch for the optically resolved demonstration array
for zc, col in ((-37.5, '#adb5bd'), (-30, '#868e96')):
    ax.add_collection3d(Poly3DCollection([[(-700, -700, zc), (2700, -700, zc), (2700, 2700, zc), (-700, 2700, zc)]], color=col, alpha=.18))
ax.add_collection3d(Poly3DCollection([[(-700, -700, 0), (2700, -700, 0), (2700, 2700, 0), (-700, 2700, 0)]], color='#cfe2ff', alpha=.10))
for i in range(3):
    for j in range(3):
        x0, y0 = i * P, j * P
        ax.plot([x0, x0], [y0, y0], [60, -45], color=BLUE, lw=3, alpha=.35)
        ax.scatter([x0 + 15], [y0], [-37.5], color=RED, s=22, depthshade=False)
        ax.scatter([x0], [y0], [-30], color=RED, s=22, depthshade=False)
        ax.plot([x0 + 15, x0], [y0, y0], [-37.5, -30], color=RED, lw=1.2)
ax.text(-650, -650, 70, '200 keV columns, 1 µm pitch\n(each site optically resolved)', color=BLUE, fontsize=7.5)
ax.text(2700, 2700, -30, '$^{15}$N δ-layer', fontsize=7); ax.text(2700, 2700, -40, '$^{14}$N δ-layer', fontsize=7)
ax.set_xlabel('x (nm)'); ax.set_ylabel('y (nm)'); ax.set_zlabel('z (nm)')
ax.set_zlim(-60, 70); ax.view_init(elev=22, azim=-55); ax.set_box_aspect((1, 1, .45))
ax.set_title('Demonstration array: one vertical NV pair per written site (z exaggerated)', fontsize=9)
fig.tight_layout(); fig.savefig(OUT / 'fig-c7v22-array-3d.svg'); fig.savefig(OUT / 'fig-c7v22-array-3d.png', dpi=220); plt.close(fig)

# ---- Fig. D: pass fraction comparison
fig, ax = plt.subplots(figsize=(6.6, 3.2))
labels = ['v5 assumption\nσ$_d$ = 4.4 nm'] + [f"{c['route']}\nσ$_ρ$ = {c['sigma_lateral_nm']} nm" for c in res['cases']]
vals = [0.221] + [c['P_J_window'] for c in res['cases']]
cols = ['#adb5bd'] + [NAVY if c['route'] == 'V2' else GOLD for c in res['cases']]
ax.bar(range(len(vals)), vals, color=cols)
for i, v in enumerate(vals): ax.text(i, v + .01, f'{v:.2f}', ha='center', fontsize=7.5)
ax.set_xticks(range(len(vals))); ax.set_xticklabels(labels, fontsize=7)
ax.set_ylabel('P( J in 150–400 kHz )'); ax.set_ylim(0, 1)
ax.set_title('Fraction of pairs in the coupling window — V1: e-beam (random axes), V2: as-grown (111) (aligned)', fontsize=8.5)
fig.tight_layout(); fig.savefig(OUT / 'fig-c7v22-pass-fraction.svg'); fig.savefig(OUT / 'fig-c7v22-pass-fraction.png', dpi=220); plt.close(fig)

# ---- Route M (recommended): molecular point-source implantation through an e-beam nanohole, plus local 200 keV
#      vacancy column. Literature anchors only (no new model): 15N2+ -> pair yield ~4 % per molecule, ~half with
#      J > 45 kHz, demonstrated pair 55 kHz with T2 0.65 ms (Yamamoto et al. 2013); C5N4Hn -> coupled triples
#      (Haruyama et al. 2019).
route_m = {'pair_yield_per_molecule': 0.04, 'fraction_J_above_45kHz': 0.5, 'demonstrated_J_kHz': 55, 'demonstrated_T2_ms': 0.65}
t_cz = 1 / (2 * 55e3)
route_m['tCZ_us_at_55kHz'] = round(t_cz * 1e6, 2)
route_m['decoherence_factor_two_qubits'] = round(math.exp(-2 * t_cz / 0.65e-3), 3)
route_m['sites_for_10_coupled_pairs_J_gt_45kHz'] = int(math.ceil(10 / (0.04 * 0.5)))
res['route_M_literature'] = route_m
(OUT / 'c7-v22-vertical-pairs.json').write_text(json.dumps(res, indent=2))
print('route M', route_m)

fig, ax = plt.subplots(figsize=(7.6, 4.4))
ax.add_patch(Rectangle((-60, -40), 120, 40, color='#f1f3f5', lw=0)); ax.plot([-60, 60], [0, 0], 'k', lw=1)
ax.add_patch(Rectangle((-60, 0), 50, 14, color='#ffe8a1', lw=0)); ax.add_patch(Rectangle((10, 0), 50, 14, color='#ffe8a1', lw=0))
ax.text(-58, 9, 'PMMA mask', fontsize=7.5); ax.text(12, 17, 'nanohole ≈ 20 nm (100 kV EBL)', fontsize=7.2, ha='left')
ax.add_patch(FancyArrowPatch((-28, 40), (-2, 2), arrowstyle='-|>', mutation_scale=9, color='#2f9e44', lw=1.4))
ax.text(-30, 41, '$^{15}$N$_2^+$ (or C$_5$N$_4$H$_n^+$) molecule:\nan atomic-scale point source', fontsize=7.5, color='#2f9e44')
for (px, pz) in ((-2.0, -6.5), (3.0, -11.0)):
    ax.add_patch(Circle((px, pz), 1.3, color=RED, zorder=5))
ax.plot([-2, 3], [-6.5, -11], color=RED, lw=1)
ax.text(5, -9, 'NV pair, separation set by\nstraggling (few nm)', fontsize=7.5, color=RED)
ax.add_patch(Polygon([[-8, 30], [8, 30], [9, -38], [-9, -38]], closed=True, color=BLUE, alpha=.10, lw=0))
ax.text(14, 34, '200 keV column: local vacancy supply\n(raises NV conversion, registered to the hole)', fontsize=7.2, color=BLUE)
ax.text(-58, -34, 'Anneal (≥ 800 °C) → strip mask → O-termination → confocal + ODMR ($^{15}$N hyperfine) + DEER (J)', fontsize=7.2)
ax.text(30, -20, 'Literature: pair 55 kHz, T$_2$ 0.65 ms\n→ t$_{CZ}$ = 9.1 µs $\\ll$ T$_2$', fontsize=7.5, color=NAVY,
        bbox=dict(boxstyle='round,pad=.4', fc='white', ec=NAVY, lw=.6))
ax.set_xlim(-62, 62); ax.set_ylim(-42, 48); ax.set_aspect('equal'); ax.axis('off')
ax.set_title('Route M — molecular point-source implantation registered to an electron-beam column (schematic, nm)', fontsize=9)
fig.tight_layout(); fig.savefig(OUT / 'fig-c7v22-route-m.svg'); fig.savefig(OUT / 'fig-c7v22-route-m.png', dpi=220); plt.close(fig)
