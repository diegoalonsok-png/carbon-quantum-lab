#!/usr/bin/env python3
"""Illustrative schematic (NOT to scale) of the C7 v7.1 first demonstration, route M, with the measurement set-up.
Complements Fig. 10 (fig_c7_v7_chip.py), which is to scale. All device values are MODEL; literature values as cited
on the site. Output: validation/results/fig-c7v71-schematic.svg/.png"""
import math, pathlib, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, FancyBboxPatch, Circle, Ellipse, FancyArrowPatch, Wedge
OUT = pathlib.Path(__file__).resolve().parent / 'results'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'svg.fonttype': 'none'})
NAVY, TEAL, PURPLE, ORANGE, GREEN, GREY, RED = '#1f3a5f', '#1b7f79', '#6a3d9a', '#c46a1b', '#2f8f3a', '#8a8f98', '#b2182b'
fig = plt.figure(figsize=(14, 9.2), facecolor='white'); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 14); ax.set_ylim(0, 9.2); ax.axis('off')
T = lambda x, y, s, **k: ax.text(x, y, s, **k)
T(7, 8.95, 'Room-temperature NV-pair chip in diamond — C7 v7.1, first demonstration (route M)', ha='center', va='top', fontsize=15, weight='bold', color=NAVY)
T(7, 8.55, 'Schematic, NOT to scale (vertical exaggerated). Theoretical design: all device values are MODEL; literature values are measurements by other groups. To-scale version: Fig. 10.',
  ha='center', va='top', fontsize=8.8, color='#555')

# ---------- process strip
steps = [('1  Grow', '¹²C epilayer 99.99 %, ~100 nm\nP-doped n-type region\n¹⁴N δ-layer (depth reference)'),
         ('2  Mask', 'PMMA, holes 20–50 nm\npitch 1 µm, 23 × 23 sites\nTi/Au marks, 100 kV EBL'),
         ('3  Implant', '¹⁵N₂⁺ through the holes\nfew keV (+ ¹²C⁺ co-implant)\n→ two ¹⁵N a few nm apart'),
         ('4  Vacancies', '200 keV e-beam column\n~20 nm spot, registered\nto each hole'),
         ('5  Anneal', '~850 °C, short (limits\nvacancy diffusion); strip,\ntri-acid clean, O-termination')]
for i, (h, b) in enumerate(steps):
    x = .35 + i * 2.70
    ax.add_patch(FancyBboxPatch((x, 7.05), 2.45, 1.2, boxstyle='round,pad=0.02,rounding_size=0.08', fc='#f4f6f9', ec=NAVY, lw=.9))
    T(x + .12, 8.12, h, weight='bold', color=NAVY, fontsize=10, va='top'); T(x + .12, 7.78, b, fontsize=8.1, va='top', linespacing=1.3)
    if i < 4: ax.add_patch(FancyArrowPatch((x + 2.47, 7.65), (x + 2.68, 7.65), arrowstyle='-|>', mutation_scale=11, color=NAVY))

# ---------- pseudo-3D block (not to scale)
X0, X1, dx, dy = 3.0, 8.6, .75, .45  # front face x-range, depth offset
def slab(y0, y1, fc, ec='#555', alpha=1):
    ax.add_patch(Polygon([(X0, y0), (X1, y0), (X1, y1), (X0, y1)], fc=fc, ec=ec, lw=.6, alpha=alpha))
    ax.add_patch(Polygon([(X1, y0), (X1 + dx, y0 + dy), (X1 + dx, y1 + dy), (X1, y1)], fc=fc, ec=ec, lw=.6, alpha=alpha * .8))
layers = [(1.20, 2.05, '#d9dbe0'), (2.05, 2.75, '#e6f2f1'), (2.75, 4.55, '#fbe3c6'), (4.55, 4.95, '#e6f2f1')]
for y0, y1, c in layers: slab(y0, y1, c)
ax.add_patch(Polygon([(X0, 4.95), (X1, 4.95), (X1 + dx, 4.95 + dy), (X0 + dx, 4.95 + dy)], fc='#eef6f5', ec='#555', lw=.6))
# delta layer (14N) inside P region
ax.plot([X0, X1], [3.05, 3.05], color=PURPLE, lw=3.2, alpha=.55); ax.plot([X1, X1 + dx], [3.05, 3.05 + dy], color=PURPLE, lw=3.2, alpha=.45)
# mask on top with holes
my = 4.95 + dy + .28
ax.add_patch(Polygon([(X0 + .1, my), (X1 - .1, my), (X1 + dx - .1, my + .32), (X0 + dx + .1, my + .32)], fc='#cfd3da', ec='#555', lw=.6, alpha=.9))
holes = [3.85, 5.4, 6.95]
for hx in holes: ax.add_patch(Ellipse((hx + .37, my + .16), .32, .12, fc='white', ec='#555', lw=.5))
T(X0 + .3, my + .2, 'PMMA mask, exploded view\n(removed before anneal)', fontsize=8, va='center', ha='right')
# ion arrows into holes
for hx in holes:
    for k in (-.12, 0, .12):
        ax.add_patch(FancyArrowPatch((hx + .37 + k, my + 1.05), (hx + .37 + k * .3, my + .22), arrowstyle='-|>', mutation_scale=8, color=PURPLE, lw=1))
T(holes[0] - .2, my + 1.15, '¹⁵N₂⁺ ions', color=PURPLE, fontsize=9, weight='bold')
# e-beam column on middle hole
cx = holes[1] + .37
ax.add_patch(Rectangle((cx - .09, 3.35), .18, my + 1.0 - 3.35, fc=GREEN, alpha=.18, ec=GREEN, lw=.6, ls='--'))
T(cx + .2, my + .95, '200 keV e⁻ column,\n~20 nm, registered', color=GREEN, fontsize=8.3, va='bottom')
# NV pairs under each hole (same depth), drawn enlarged
for hx in holes:
    c = hx + .37
    p1, p2 = (c - .13, 4.20), (c + .12, 4.02)
    ax.plot(*zip(p1, p2), color='k', lw=.8)
    for p in (p1, p2): ax.add_patch(Circle(p, .075, fc=TEAL, ec='k', lw=.5, zorder=5))
# labels left
lab = [(4.75, 'O-terminated surface region', TEAL), (4.11, 'two ¹⁵NV⁻ from one molecule\n5–10 nm deep, few nm apart', TEAL),
       (3.7, 'P-doped n-type region (stabilises NV⁻)', ORANGE), (3.05, '¹⁴N δ-layer: depth reference only\n(no ¹⁵N layer in route M)', PURPLE),
       (2.4, 'undoped ¹²C', '#4a6b6a'), (1.62, '(111) diamond substrate, > 100 µm', '#444')]
for y, s, c in lab:
    T(X0 - .1, y, s, ha='right', va='center', fontsize=8.2, color=c)
bx = X1 + dx + .18
ax.plot([bx, bx + .08, bx + .08, bx], [2.05 + dy, 2.05 + dy, 4.95 + dy, 4.95 + dy], color=TEAL, lw=.9)
T(bx + .15, 3.5 + dy, '¹²C epilayer\n99.99 % ¹²C\n~100 nm', fontsize=8.2, color=TEAL, va='center')
# [111] arrow
ax.add_patch(FancyArrowPatch((X1 + dx + .35, 1.15), (X1 + dx + .35, 2.0), arrowstyle='-|>', mutation_scale=11, color='k'))
T(X1 + dx + .45, 1.55, '[111] surface normal', fontsize=8, va='center')
T((X0 + X1) / 2, 1.0, 'Every hole: one implanted ¹⁵N₂⁺ site. ~4 % become a coupled pair; half with J > 45 kHz (measured).', ha='center', fontsize=8.3, color='#333')
# zoom inset on one pair
ix, iy = 10.05, 4.3
ax.add_patch(FancyBboxPatch((ix - .05, iy - .05), 1.55, 1.75, boxstyle='round,pad=0.02,rounding_size=0.06', fc='white', ec=TEAL, lw=.8))
ax.plot([holes[2] + .55, ix - .05], [4.1, iy + .6], color=TEAL, lw=.5, ls=':')
q1, q2 = (ix + .45, iy + 1.2), (ix + 1.05, iy + .55)
ax.plot(*zip(q1, q2), color='k', lw=1)
for q in (q1, q2): ax.add_patch(Circle(q, .12, fc=TEAL, ec='k', lw=.6, zorder=5))
T(ix + .1, iy + 1.55, 'pair (zoom)', fontsize=7.8, weight='bold', color=TEAL)
T(ix + .08, iy + .25, '¹⁵N: I = 1/2\nhyperfine 3.03 MHz\nJ ≈ 55 kHz typical', fontsize=7.2, va='center')

# ---------- measurement panel
mx = 11.75
ax.add_patch(FancyBboxPatch((mx - .1, 1.0), 2.3, 5.75, boxstyle='round,pad=0.02,rounding_size=0.08', fc='#eef3fa', ec=NAVY, lw=.9))
T(mx + .05, 6.6, 'Measurement', weight='bold', color=NAVY, fontsize=10.5, va='top')
ax.add_patch(Polygon([(mx + .55, 6.05), (mx + 1.05, 6.05), (mx + .95, 5.55), (mx + .65, 5.55)], fc='#9aa0a8', ec='#333', lw=.6))
ax.add_patch(Polygon([(mx + .8, 5.55), (mx + .55, 4.9), (mx + 1.05, 4.9)], fc=GREEN, alpha=.35, ec='none'))
T(mx + 1.15, 5.85, 'confocal\n532 nm', fontsize=7.6, va='center')
ax.add_patch(Rectangle((mx + .35, 4.72), .9, .13, fc='#d4a017', ec='#7a5c00', lw=.5)); T(mx + .3, 4.5, 'MW line ~2.87 GHz', fontsize=7.6)
ax.add_patch(Rectangle((mx + 1.55, 4.9), .35, .6, fc=RED, ec='k', lw=.5)); ax.add_patch(Rectangle((mx + 1.55, 4.9), .35, .3, fc='#3b6fb6', ec='k', lw=.5))
T(mx + .1, 4.05, 'magnet: B = 2–3 mT ∥ [111]\n(sample normal)', fontsize=7.6)
ax.add_patch(FancyArrowPatch((mx + 1.72, 4.3), (mx + 1.72, 4.85), arrowstyle='-|>', mutation_scale=8, color='k', lw=.8)); T(mx + 1.8, 4.5, 'B', fontsize=8, weight='bold')
# DEER mini-plot
dax = fig.add_axes([(mx + .2) / 14, 2.35 / 9.2, 1.85 / 14, 1.45 / 9.2]); t = np.linspace(0, 40, 400)
dax.plot(t, .5 + .5 * np.cos(2 * math.pi * .055 * t), color=ORANGE, lw=1); dax.plot(t, .5 + .5 * np.cos(2 * math.pi * .0631 * t), color=NAVY, lw=1)
dax.set_xlabel('τ (µs)', fontsize=7); dax.set_yticks([]); dax.tick_params(labelsize=6.5); dax.set_title('DEER: oscillation at J', fontsize=7.6, loc='left')
T(mx + .05, 1.72, 'J = 0.045–0.25 MHz (kHz range)\norange 55 kHz · navy 63 kHz', fontsize=7.2, va='top')

# ---------- key values
ax.add_patch(FancyBboxPatch((.35, .1), 13.3, .72, boxstyle='round,pad=0.02,rounding_size=0.06', fc='#f7f7f7', ec='#999', lw=.7))
T(.5, .72, 'Key values (v7.1)', weight='bold', fontsize=9.2, va='top', color=NAVY)
T(.5, .45, '¹⁴N I = 1 (2.16 MHz) · ¹⁵N I = 1/2 (3.03 MHz)  |  J ≥ 45 kHz; t_CZ ≤ 11 µs  |  orientation addressing ≈ 17–18 MHz/mT  |  NV⁻ > 99 % after charge pre-selection  |  ~500 sites → ~10 pairs with J > 45 kHz  |  12.6–36.1 k USD, 3–4 months',
  fontsize=8.1, va='top')
for ext in ('svg', 'png'): fig.savefig(OUT / f'fig-c7v71-schematic.{ext}', dpi=150, facecolor='white')
