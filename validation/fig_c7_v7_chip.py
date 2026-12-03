#!/usr/bin/env python3
"""Figure: C7 v7 one-pair chip — process, cross-sections to scale (nm), addressing spectrum, DEER, four bottlenecks.
All device values are MODEL; literature values as cited on the site. Output: validation/results/fig-c7v7-chip.svg/.png"""
import math, pathlib, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle, FancyArrowPatch
OUT = pathlib.Path(__file__).resolve().parent / 'results'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5, 'axes.linewidth': .6, 'svg.fonttype': 'none'})
NAVY, TEAL, PURPLE, ORANGE, GREY, RED = '#1f3a5f', '#1b7f79', '#6a3d9a', '#c46a1b', '#8a8f98', '#b2182b'
fig = plt.figure(figsize=(13, 8.4), facecolor='white')
fig.text(.5, .975, 'C7 v7 — one coupled NV pair in diamond at 300 K: process, geometry to scale, addressing and readout', ha='center', fontsize=13, weight='bold', color=NAVY)
fig.text(.5, .952, 'Theoretical design (MODEL). 0 prototypes. Literature values are measurements by other groups. δ-layer depths illustrative. Source: validation/fig_c7_v7_chip.py', ha='center', fontsize=8.5, color='#555')

# ---- process strip
steps = [('1  Substrate + epilayer', 'CVD (111) plate, Ra < 0.5 nm\nPECVD ¹²C 99.99 %, ~100 nm\nP-doped n-type; δ-layers (SIMS):\n¹⁴N; + ¹⁵N 7.5 nm above (route V)'),
         ('2  Nanohole mask', '100 kV EBL, Ti/Au marks\nPMMA holes 20–50 nm\n1 µm pitch, 23 × 23 sites'),
         ('3  Molecular implant', '¹⁵N₂⁺ at a few keV\n(+ ¹²C⁺ co-implant)\n~4 % pairs per molecule'),
         ('4  Vacancy column', '200 keV e-beam, ~20 nm spot\nregistered to each hole\ndose set on test fields'),
         ('5  Anneal + surface', 'vacuum, ~850 °C, short\nmask strip, tri-acid clean\nO-termination'),
         ('6  Measure', 'confocal map · ODMR\nDEER per site (J)\nsingle-shot charge · T₂ · CZ')]
for i, (t, b) in enumerate(steps):
    x = .025 + i * .1595
    ax = fig.add_axes([x, .80, .148, .13]); ax.axis('off')
    ax.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle='round,pad=0,rounding_size=0.04', fc='#f4f6f9', ec=NAVY, lw=.8, transform=ax.transAxes))
    ax.text(.06, .86, t, weight='bold', color=NAVY, fontsize=9, va='top', transform=ax.transAxes)
    ax.text(.06, .62, b, fontsize=7.8, va='top', linespacing=1.35, transform=ax.transAxes)
    if i < 5: fig.add_artist(FancyArrowPatch((x + .149, .865), (x + .159, .865), arrowstyle='-|>', mutation_scale=9, color=NAVY, lw=.8))

# ---- cross-sections to scale
def section(rect, title, mode):
    ax = fig.add_axes(rect); ax.set_xlim(-20, 20); ax.set_ylim(30, -4); ax.set_aspect('equal')
    ax.set_title(title, loc='left', fontsize=9.5, weight='bold', color=NAVY)
    ax.add_patch(Rectangle((-20, 0), 40, 30, fc='#fbf3e8', ec='none'))
    ax.text(-19.5, 29.2, '¹²C epilayer, P-doped (n-type)', fontsize=7.3, color=ORANGE)
    ax.axhline(0, color='k', lw=.9)
    if mode == 'V': ax.text(-19.5, -1.2, 'O-terminated surface', fontsize=7.3)
    sig = 3.55 / (2 * math.sqrt(2 * math.log(2)))
    layers = ((10, TEAL, '¹⁵N δ-layer (FWHM 3.55 nm)'), (17.5, PURPLE, '¹⁴N δ-layer (FWHM 3.55 nm)'))
    if mode == 'M': layers = ((17.5, PURPLE, '¹⁴N δ-layer only (depth reference)'),)
    for zc, col, lab in layers:
        zz = np.linspace(zc - 4, zc + 4, 60)
        for z0, z1, a in zip(zz[:-1], zz[1:], np.exp(-((zz[:-1] - zc) ** 2) / (2 * sig ** 2))):
            ax.add_patch(Rectangle((-20, z0), 40, z1 - z0, fc=col, alpha=.22 * a, ec='none'))
        ax.text(-19.5, zc + .5, lab, fontsize=7, color=col, va='center')
    if mode == 'V':
        ax.add_patch(Rectangle((-10, 0), 20, 30, fc='#7fbf7b', alpha=.12, ec='#4d9a4a', lw=.6, ls='--'))
        ax.text(0, 2.2, '200 keV vacancy column, ~20 nm', ha='center', fontsize=7, color='#2f6b3a')
        p1, p2 = np.array([1.2, 10.3]), np.array([-1.0, 17.6])
        ax.plot(*zip(p1, p2), color='k', lw=.8)
        for p, c, s in ((p1, TEAL, '¹⁵NV⁻ (I = 1/2)'), (p2, PURPLE, '¹⁴NV⁻ (I = 1)')):
            ax.add_patch(Circle(p, .55, fc=c, ec='k', lw=.5)); ax.text(p[0] + 1.3, p[1], s, fontsize=7.3, va='center')
        ax.annotate('', xy=(2.6, 10), xytext=(2.6, 17.5), arrowprops=dict(arrowstyle='<->', lw=.7))
        ax.text(3.1, 14, 'd ≈ 7.5 nm\nalong [111]', fontsize=7.3, va='center')
        ax.text(-19.5, 22.5, 'Pair vector tilts when the two NVs are offset\nlaterally (ρ); J falls towards the magic angle.\nP(one NV in each layer) ≤ e⁻² = 0.135', fontsize=7, va='top', color='#333')
    else:
        ax.add_patch(Rectangle((-20, -3.2), 10, 3.2, fc='#d9d9d9', ec='#555', lw=.5, hatch='////')); ax.add_patch(Rectangle((10, -3.2), 10, 3.2, fc='#d9d9d9', ec='#555', lw=.5, hatch='////'))
        ax.text(-19.5, 1.6, 'PMMA mask, 20 nm hole shown (removed before anneal)', fontsize=6.6)
        p1, p2 = np.array([-1.8, 6.4]), np.array([1.9, 8.9])
        ax.plot(*zip(p1, p2), color='k', lw=.8)
        for p in (p1, p2): ax.add_patch(Circle(p, .55, fc=TEAL, ec='k', lw=.5))
        ax.text(3.2, 8.5, 'two ¹⁵NV⁻ from one ¹⁵N₂⁺\nspacing: straggling, few nm\nrandom axes: 3/4 addressable', fontsize=7, va='center')
        ax.text(-19.5, 22.5, 'Measured: ~4 % pairs per molecule, half with\nJ > 45 kHz; one pair at 55 kHz, T₂ = 0.65 ms\n(Yamamoto 2013). No ¹⁵N δ-layer here: ¹⁵N\nhyperfine must identify the implanted pair.', fontsize=7, va='top', color='#333')
    ax.set_xlabel('lateral position (nm)'); ax.set_ylabel('depth (nm)'); ax.tick_params(labelsize=7)
    ax.plot([8, 18], [28.4, 28.4], color='k', lw=1.4); ax.text(13, 27.6, '10 nm', ha='center', fontsize=7)
section([.035, .27, .30, .48], '(a) Route V — vertical pair from δ-layers (to scale)', 'V')
section([.355, .27, .30, .48], '(b) Route M — molecular pair (to scale)', 'M')

# ---- addressing spectrum (exact Hamiltonian)
D, g = 2870.0, 28.025; Sz = np.diag([1., 0, -1]); Sx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / math.sqrt(2)
def lines(B, th):
    e = np.sort(np.linalg.eigvalsh(D * Sz @ Sz + g * B * (math.cos(th) * Sz + math.sin(th) * Sx))); return e[1] - e[0], e[2] - e[0]
ax = fig.add_axes([.725, .61, .255, .14]); B = 3.0
la, lm = lines(B, 0), lines(B, math.acos(-1 / 3))
for f in la: ax.vlines(f, 0, 1, color=TEAL, lw=2)
for f in lm: ax.vlines(f, 0, .75, color=GREY, lw=2)
sep, a, m = min((abs(p - q), p, q) for p in la for q in lm)
ax.annotate('', xy=(a, 1.1), xytext=(m, 1.1), arrowprops=dict(arrowstyle='<->', lw=.7)); ax.text((a + m) / 2, 1.18, f'{sep:.0f} MHz', ha='center', fontsize=7.5)
ax.set_xlim(2760, 2980); ax.set_ylim(0, 1.45); ax.set_yticks([]); ax.set_xlabel('microwave frequency (MHz)', fontsize=7.5); ax.tick_params(labelsize=7)
ax.set_title(f'(c) Addressing by orientation, B = {B:.0f} mT ∥ [111]', loc='left', fontsize=9.5, weight='bold', color=NAVY)
ax.text(2765, 1.32, 'teal: aligned NV · grey: 3 classes at 109.5°', fontsize=7, va='center')
ax.text(2760, -0.62, 'closest-line separation ≈ 17–18 MHz per mT (not 37)\nhyperfine ¹⁴N 2.16 / ¹⁵N 3.03 MHz: fine selection only', fontsize=6.8, va='top', clip_on=False)

# ---- DEER
ax = fig.add_axes([.725, .29, .255, .16]); t = np.linspace(0, 40, 600)
for J, c, lab in ((63.1, NAVY, 'mixed vertical pair at 3 mT, J = 63 kHz (t_CZ 7.9 µs)'), (55, ORANGE, 'measured molecular pair, J = 55 kHz (t_CZ 9.1 µs)')):
    ax.plot(t, .5 + .5 * np.cos(2 * math.pi * J * 1e-3 * t) * np.exp(-2 * t / 650), color=c, lw=1.1, label=lab)
ax.set_xlabel('DEER free evolution τ (µs)', fontsize=7.5); ax.set_ylabel('signal (model)', fontsize=7.5); ax.set_ylim(-.05, 1.42); ax.tick_params(labelsize=7)
ax.legend(frameon=False, fontsize=6.8, loc='upper right'); ax.set_title('(d) DEER oscillation at J (kHz, not MHz)', loc='left', fontsize=9.5, weight='bold', color=NAVY)

# ---- bottlenecks
items = [('1  Occupancy', 'P(exactly one NV per layer) ≤ e⁻² = 0.135.\nRoute M avoids it: ~4 % coupled pairs\nper implanted molecule (measured).'),
         ('2  Lateral coincidence', 'Angular factor + layer width (3.55 / 1.6 nm):\n32–44 % in 150–400 kHz at σ_lat = 2.5 nm (not 83 %).\nDemonstrated single-NV placement: 46–102 nm.'),
         ('3  Coupling vs addressing', 'Collinear J = 247 kHz needs parallel axes;\naddressing needs different axes.\nMixed pair: J = 63–69 kHz at 2–3 mT\n(full Hamiltonian) → window J ≥ 45 kHz.'),
         ('4  From 1 pair to 16 cells', 'One pair is a two-qubit device, not a processor.\nNeeds T₂ at 10–20 nm depth (surface noise)\nand reproducibility over ~500 sites.')]
for i, (t, b) in enumerate(items):
    x = .025 + i * .2405
    ax = fig.add_axes([x, .03, .228, .145]); ax.axis('off')
    ax.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle='round,pad=0,rounding_size=0.04', fc='#fdf1f0', ec=RED, lw=.8, transform=ax.transAxes))
    ax.text(.05, .86, t, weight='bold', color=RED, fontsize=9.5, va='top', transform=ax.transAxes)
    ax.text(.05, .6, b, fontsize=7.8, va='top', linespacing=1.4, transform=ax.transAxes)
fig.text(.025, .19, 'Four bottlenecks before a processor', weight='bold', fontsize=10.5, color=RED)
fig.text(.975, .19, 'Yield (engine v7): 0.29–0.33 per occupied site · 0.04 per written site · route M: ~500 sites → ~10 pairs with J > 45 kHz · 12.6–36.1 k USD, 3–4 months with a partner lab',
         ha='right', fontsize=7.8, color='#333')
for ext in ('svg', 'png'): fig.savefig(OUT / f'fig-c7v7-chip.{ext}', dpi=160, facecolor='white')
