#!/usr/bin/env python3
"""Model calculations and figures for the C7-64, C7-Ring and C7-Compute proposal pages (MODEL only, 0 prototypes).
Outputs JSON and figures in validation/results/proposals/. Seed 20261203. Run: python3 validation/proposals/proposals_model.py"""
import json, math, pathlib, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.linalg import expm
from scipy.stats import binom
OUT = pathlib.Path(__file__).resolve().parents[1] / 'results' / 'proposals'; OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'svg.fonttype': 'none', 'svg.hashsalt': 'cql'})
NAVY, ORANGE, TEAL, GREY, RED = '#1f3a5f', '#c46a1b', '#1b7f79', '#8a8f98', '#b2182b'
D0 = 52.07  # MHz nm^3
res = {}
rng = np.random.default_rng(20261203)

# ---------------- C7-64
p_meas = 0.014  # measured-factor yield per site (route M, addressable)
sites = np.arange(2000, 12001, 100)
P64_fixed = 1 - binom.cdf(63, sites, p_meas)
# engine-6-like uncertainty on the per-site probability
def beta(m, lo, hi, n):
    sd = (hi - lo) / 4; k = m * (1 - m) / sd ** 2 - 1; return rng.beta(m * k, (1 - m) * k, n)
ps = beta(0.04, .02, .06, 4000) * beta(.5, .4, .6, 4000) * .75 * beta(.92, .85, .95, 4000) * beta(.7, .4, .9, 4000)
P64_unc = np.array([float((1 - binom.cdf(63, n, ps)).mean()) for n in sites])
res['c7_64'] = {'mean_pairs_4624_fixed': round(4624 * p_meas, 1), 'P_ge64_4624_fixed': round(float(1 - binom.cdf(63, 4624, p_meas)), 2),
                'p_site_with_uncertainty_mean': round(float(ps.mean()), 4), 'mean_pairs_4624_uncertain': round(4624 * float(ps.mean()), 1),
                'P_ge64_4624_uncertain': round(float((1 - binom.cdf(63, 4624, ps)).mean()), 2),
                'sites_for_P90_fixed': int(sites[np.argmax(P64_fixed >= .9)]), 'sites_for_P90_uncertain': int(sites[np.argmax(P64_unc >= .9)]) if (P64_unc >= .9).any() else '>12000',
                'J_between_pairs_1um_Hz': round(2 * D0 / 1000 ** 3 * 1e6, 3)}
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.3))
g = np.arange(8); X, Y = np.meshgrid(g, g)
ax[0].scatter(X, Y, s=60, c=TEAL, edgecolor='k', lw=.4); ax[0].set_aspect('equal'); ax[0].set_xticks(g); ax[0].set_yticks(g)
ax[0].set_xticklabels([f'{i}' for i in g]); ax[0].set_yticklabels([f'{i}' for i in g])
ax[0].set_xlabel('µm (pitch 1.0 µm)'); ax[0].set_title('(a) logical 8 × 8 array: 64 independent pairs', loc='left', fontsize=9)
ax[0].text(3.5, -1.3, f"neighbouring pairs 1 µm apart: J ≤ {res['c7_64']['J_between_pairs_1um_Hz']} Hz (no coupling)", ha='center', fontsize=7.5)
ax[1].plot(sites, P64_fixed, color=NAVY, label='per-site yield 0.014 (measured factors)')
ax[1].plot(sites, P64_unc, color=ORANGE, label='with factor uncertainty, T₂ and charge (engine 6)')
ax[1].axvline(4624, color=GREY, ls=':'); ax[1].text(4700, .05, '4,624 sites', fontsize=7.5, color=GREY)
ax[1].set_xlabel('written sites'); ax[1].set_ylabel('P(≥ 64 usable pairs)'); ax[1].set_ylim(0, 1); ax[1].legend(frameon=False, fontsize=7.2, loc='lower right')
ax[1].set_title('(b) sites needed for 64 usable pairs', loc='left', fontsize=9)
fig.tight_layout(); [fig.savefig(OUT / f'fig-c7-64.{e}', dpi=150, facecolor='white') for e in ('svg', 'png')]; plt.close(fig)

# ---------------- C7-Ring: XY (flip-flop) quantum walk on an 8-site ring, single excitation
N = 8; d = 15.0; Jff = D0 / d ** 3 * 1e3  # kHz, NV axes perpendicular to in-plane pair vectors (factor 1)
H = np.zeros((N, N))
for i in range(N): H[i, (i + 1) % N] = H[(i + 1) % N, i] = Jff / 2  # exchange amplitude (S+S- + h.c.)/2 for spin-1/2 qubits
ts = np.linspace(0, 150, 301)  # us
pos = np.arange(N); dist = np.minimum(pos, N - pos)
sig_q = []; pops = []
for t in ts:
    psi = expm(-2j * math.pi * H * t * 1e-3)[:, 0]; p = np.abs(psi) ** 2; pops.append(p); sig_q.append(math.sqrt((p * dist ** 2).sum()))
# classical random walk with the same hopping rate
L = -np.diag(np.full(N, 2 * Jff / 2)) + 2 * math.pi * 0 + 0
Lc = np.zeros((N, N))
for i in range(N): Lc[i, (i + 1) % N] = Lc[(i + 1) % N, i] = Jff / 2 * 2 * math.pi * 1e-3
np.fill_diagonal(Lc, -Lc.sum(0))
sig_c = [math.sqrt((expm(Lc * t)[:, 0] * dist ** 2).sum()) for t in ts]
res['c7_ring'] = {'N': N, 'neighbour_distance_nm': d, 'J_neighbour_kHz_factor1': round(Jff, 1), 'J_neighbour_kHz_collinear': round(2 * Jff, 1),
                  'radius_nm': round(d / (2 * math.sin(math.pi / N)), 2), 'tCZ_neighbour_us': round(1e3 / (2 * Jff), 1)}
# GHZ fidelity estimate: 7 two-qubit gates + dephasing of an N-qubit GHZ (coherence decays N times faster)
def F_ghz(n, Fg, T2_us, tCZ_us, t_hold_us=0):
    t_prep = (n - 1) * tCZ_us
    return Fg ** (n - 1) * 0.5 * (1 + math.exp(-n * (t_prep / 2 + t_hold_us) / T2_us))
imax = int(np.argmax([q[4] for q in pops])); res['c7_ring']['antipode_peak'] = {'time_us': float(ts[imax]), 'population_site4': round(float(pops[imax][4]), 3)}
res['c7_ring']['GHZ_fidelity'] = {f'N={n}, Fg={Fg}, T2={T2} us': round(F_ghz(n, Fg, T2, 1e3 / (2 * Jff)), 3) for n in (4, 8) for Fg in (0.99, 0.95) for T2 in (300, 650)}
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.2))
th = np.linspace(0, 2 * math.pi, 200); R = res['c7_ring']['radius_nm']
ax[0].plot(R * np.cos(th), R * np.sin(th), color=GREY, lw=.6)
pp = np.exp(2j * math.pi * pos / N) * R
ax[0].scatter(pp.real, pp.imag, s=80, c=TEAL, edgecolor='k', zorder=3)
for i in range(N): ax[0].text(pp.real[i] * .75, pp.imag[i] * .75, str(i), ha='center', va='center', fontsize=7)
ax[0].set_aspect('equal'); ax[0].set_xlabel('nm'); ax[0].set_title(f'(a) 8 NVs, d = {d:.0f} nm, R = {R:.1f} nm', loc='left', fontsize=9)
ax[1].plot(ts, sig_q, color=NAVY, label='quantum walk (exchange)'); ax[1].plot(ts, sig_c, color=ORANGE, ls='--', label='classical hopping, same rate')
ax[1].set_xlabel('time (µs)'); ax[1].set_ylabel('rms ring distance (sites)'); ax[1].legend(frameon=False, fontsize=7.2); ax[1].set_title('(b) spreading: ballistic vs diffusive', loc='left', fontsize=9)
ax[2].imshow(np.array(pops).T, aspect='auto', origin='lower', extent=[ts[0], ts[-1], -.5, N - .5], cmap='viridis')
ax[2].set_xlabel('time (µs)'); ax[2].set_ylabel('site'); ax[2].set_title('(c) site population, excitation starts at 0', loc='left', fontsize=9)
fig.tight_layout(); [fig.savefig(OUT / f'fig-c7-ring.{e}', dpi=150, facecolor='white') for e in ('svg', 'png')]; plt.close(fig)

# ---------------- C7-Compute
dd = np.linspace(7, 30, 200)
res['c7_compute'] = {f'd={x} nm': {'J_collinear_kHz': round(2 * D0 / x ** 3 * 1e3, 1), 'J_perp_kHz': round(D0 / x ** 3 * 1e3, 1),
                     'tCZ_collinear_us': round(1e3 / (2 * 2 * D0 / x ** 3 * 1e3), 1), 'tCZ_perp_us': round(1e3 / (2 * D0 / x ** 3 * 1e3), 1)} for x in (7.5, 10.9, 20, 25)}
p_hole = 0.04 * 0.5
res['c7_compute']['yield'] = {'p_usable_pair_per_hole': p_hole, 'p_two_holes_both_usable': p_hole ** 2,
                              'attempts_for_one_success_without_inter_window': int(1 / p_hole ** 2)}
def F_inter(t_us, T2_us): return 0.5 * (1 + math.exp(-2 * t_us / T2_us)) * 0 + math.exp(-t_us / T2_us)
ks = np.arange(0, 21)
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.2))
ax[0].set_xlim(-30, 30); ax[0].set_ylim(-14, 14); ax[0].set_aspect('equal')
for cx, lab in ((-10, 'pair A'), (10, 'pair B')):
    ax[0].scatter([cx - 1.5, cx + 1.5], [-3.6, 3.6], s=80, c=TEAL, edgecolor='k', zorder=3); ax[0].plot([cx - 1.5, cx + 1.5], [-3.6, 3.6], color='k', lw=.8)
    ax[0].text(cx, -10, lab, ha='center', fontsize=8)
ax[0].annotate('', xy=(8.5, 3.6), xytext=(-8.5, 3.6), arrowprops=dict(arrowstyle='<->', lw=.7)); ax[0].text(0, 5.2, '≈ 20 nm (inter-pair)', ha='center', fontsize=7.5)
ax[0].text(-10, 8.5, '7.5–10.9 nm', ha='center', fontsize=7.5); ax[0].set_xlabel('nm'); ax[0].set_title('(a) C7-Compute-4 (not to scale vertically)', loc='left', fontsize=9)
ax[1].semilogy(dd, 2 * D0 / dd ** 3 * 1e3, color=NAVY, label='collinear (factor 2)'); ax[1].semilogy(dd, D0 / dd ** 3 * 1e3, color=ORANGE, label='perpendicular (factor 1)')
ax[1].axhline(45, color=GREY, ls=':', lw=.8); ax[1].text(29, 50, 'intra-pair window 45 kHz', ha='right', fontsize=7)
ax[1].set_xlabel('distance (nm)'); ax[1].set_ylabel('J (kHz)'); ax[1].legend(frameon=False, fontsize=7.2); ax[1].set_title('(b) coupling vs distance', loc='left', fontsize=9)
for T2, c, lab in ((300, RED, 'T₂ = 0.3 ms (shallow, low end)'), (650, NAVY, 'T₂ = 0.65 ms (measured pair)'), (2000, GREY, 'T₂ = 2 ms (bulk ¹²C with DD; not shown at 5–10 nm)')):
    ax[2].plot(ks, [math.exp(-k * 38.5 / T2) for k in ks], color=c, label=lab)
ax[2].axhline(.8, color='k', ls=':', lw=.7); ax[2].set_xlabel('inter-pair CZ gates (20 nm collinear, 38.5 µs each)'); ax[2].set_ylabel('dephasing factor'); ax[2].set_ylim(0, 1)
ax[2].legend(frameon=False, fontsize=6.8); ax[2].set_title('(c) circuit depth budget', loc='left', fontsize=9)
fig.tight_layout(); [fig.savefig(OUT / f'fig-c7-compute.{e}', dpi=150, facecolor='white') for e in ('svg', 'png')]; plt.close(fig)
res['c7_compute']['depth_to_0p8'] = {f'T2={T2} us': int(math.floor(-math.log(.8) * T2 / 38.5)) for T2 in (300, 650, 2000)}
(OUT / 'proposals-model.json').write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
