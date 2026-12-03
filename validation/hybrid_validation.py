#!/usr/bin/env python3
"""Independent validation of the hybrid NV-diamond / ABC-trilayer-graphene design (Zenodo v1.1, CQ-006 rev D),
and dimensionally consistent reference drawings generated from the design values.

Run:  python3 validation/hybrid_validation.py
Out:  validation/results/hybrid-validation.json, fig-hybrid-cross-section.svg, fig-hybrid-top-view.svg
"""
import json, math, pathlib

import numpy as np
from scipy import constants as C

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / 'validation' / 'results'
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- design values (CQ-006 rev D, v1.1-v1.4 reference table)
STACK = [  # bottom -> top, thickness in nm
    ('hBN spacer', 10.0), ('Graphene bottom gate (G-, -3 V)', 0.34), ('hBN', 10.0),
    ('ABC trilayer channel (0 V)', 1.02), ('hBN', 10.0), ('Graphene top gate (G+, +3 V)', 0.34), ('hBN cap', 10.0),
]
NV_DEPTH = 10.0        # nm below the diamond surface (figure value)
V_GATE = 3.0           # V, +3 / 0 / -3
ISD = 14.1e-9          # A, historical model reference
EG = 88.3e-3           # eV, historical model reference
PITCH, N_NV = 2.0, 5   # um
CHANNELS = {'CQ-006 rev D nominal 10 × 5 µm': (10.0, 5.0), 'later candidate 12 × 12 µm': (12.0, 12.0)}
SENS_AC = 4.9e-9       # T/sqrt(Hz), author-reported at 0.3 K

v = {}
total = sum(t for _, t in STACK)
v['stack_total_nm'] = round(total, 2)
v['stack_reference_value_nm'] = 41.70
v['figure_values_nm'] = {'image_20261201_144400 (zoom table)': 51.68}

# gate field and breakdown
E = V_GATE / 10.0  # V/nm across each 10 nm hBN
v['gate_field_V_per_nm'] = E
v['hBN_breakdown_V_per_nm'] = 1.2  # ~12 MV/cm, Hattori et al. 2015
v['breakdown_margin'] = round(1.2 / E, 1)

# band gap vs temperature
for T in (0.3, 4, 77, 300):
    v.setdefault('Eg_over_kT', {})[f'{T}K'] = round(EG / (C.k * T / C.e), 1)
    v.setdefault('intrinsic_activation_factor_exp(-Eg/2kT)', {})[f'{T}K'] = float(f'{math.exp(-EG / (2 * C.k * T / C.e)):.3g}')
v['Eg_vs_literature'] = 'within the <=120 meV field-induced gap observed in ABC trilayer (Lui et al. 2011)'

# NV T2 at 300 K: author model vs measurements
v['T2_300K'] = {'author_v1.4_model_us': 0.0016, 'measured_single_NV_natural_13C_us': '>600 (Stanwix et al. 2010; Maze et al. 2008)',
                'measured_12C_enriched_us': '1800 (Balasubramanian et al. 2009), 2400 (Herbschleb et al. 2019)',
                'C7_track_assumption_us': '300-500', 'ratio_measured_over_model': round(600 / 0.0016)}

# magnetic field of the channel current at the NV (wide-sheet limit B = mu0 I / 2w, valid for w >> distance)
dist = NV_DEPTH + STACK[0][1] + STACK[1][1] + STACK[2][1] + STACK[3][1] / 2
v['NV_to_channel_distance_nm'] = round(dist, 2)
for name, (L, W) in CHANNELS.items():
    w = W * 1e-6
    B_sheet = C.mu_0 * ISD / (2 * w)
    # finite strip, field at the centre line: B = (mu0 I / (pi w)) * atan(w / 2d)
    B_strip = C.mu_0 * ISD / (math.pi * w) * math.atan(w / (2 * dist * 1e-9))
    t5 = (5 * SENS_AC / B_strip) ** 2
    inside = sum(1 for i in range(N_NV) for j in range(N_NV)
                 if abs((i - 2) * PITCH) <= L / 2 and abs((j - 2) * PITCH) <= W / 2)
    v.setdefault('channel', {})[name] = {'B_nT': round(B_strip * 1e9, 3), 'B_sheet_limit_nT': round(B_sheet * 1e9, 3),
                                          'time_for_SNR5_at_4.9nT_per_rtHz_s': round(t5, 1),
                                          'NV_sites_over_channel_of_25': inside}

# optical quenching of NV fluorescence by the nearest graphene layer (d^-4 energy transfer)
d_g = NV_DEPTH + STACK[0][1]
v['NV_to_bottom_graphene_nm'] = d_g
for label, d0 in (('d0_8.1nm_from_30pct_at_10nm', 10 / (7 / 3) ** 0.25), ('d0_15nm_reported_Forster_distance', 15.0)):
    v.setdefault('graphene_quenching_efficiency', {})[label] = round(1 / (1 + (d_g / d0) ** 4), 3)
v['optical_absorption_5_graphene_monolayers_one_pass'] = round(1 - (1 - 0.023) ** 5, 3)

# NV-NV dipolar coupling at the array pitch vs script Simulaciones-Torch-V12.py TEST 6 (J = 5 kHz (2/d)^3, d in um)
g, muB = 2.0028, C.physical_constants['Bohr magneton'][0]
D0 = C.mu_0 / (4 * math.pi) * (g * muB) ** 2 / C.h * 1e27  # Hz nm^3
J2um = D0 * 2 / 2000.0 ** 3
v['NV_NV_dipolar_at_2um_pitch'] = {'physical_max_Hz': float(f'{J2um:.3g}'), 'script_V12_test6_Hz': 5000.0,
                                   'overestimate_factor': float(f'{5000.0 / J2um:.3g}'),
                                   'consequence': 'NV-NV interaction cannot explain a T2 dependence on the number of NVs at 2 um pitch; '
                                                  'a density effect must come from implantation damage or the nitrogen/paramagnetic background and be modelled as such.'}
v['process_flow_vs_stack'] = ('Viabilidad-Litografia, steps 3-4: bottom hBN then ABC trilayer directly; the 41.70 nm stack needs '
                              'hBN / graphene G- / hBN below the channel, so the bottom-gate graphene and its hBN must be transferred before the ABC layer.')
(OUT / 'hybrid-validation.json').write_text(json.dumps(v, indent=2, ensure_ascii=False))
print(json.dumps(v, indent=1))

# ---------------------------------------------------------------- reference drawings (to scale where stated)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Circle

plt.rcParams.update({'font.family': 'serif', 'font.size': 8.5, 'svg.fonttype': 'none'})
COL = {'hBN': '#dbe9f4', 'gate': '#2b4f7a', 'chan': '#111111', 'dia': '#e6e6e6', 'au': '#c9a227', 'nv': '#b3261e'}

# cross-section: vertical axis to scale in nm; lateral axis schematic
fig, ax = plt.subplots(figsize=(7.4, 4.6))
x0, x1 = 0, 100
ax.add_patch(Rectangle((x0, -26), x1, 26, color=COL['dia'], lw=0))
ax.text(50, -20.5, 'Diamond substrate (300 µm, truncated)  ·  NV depth 10 nm', ha='center', va='center')
ax.plot([x0, x1], [-24.5, -24.5], color='#999', lw=.6, ls=(0, (6, 3)))
for xs in np.linspace(14, 86, 5):
    ax.add_patch(Circle((xs, -NV_DEPTH), 1.1, color=COL['nv'], zorder=4))
ax.text(91, -NV_DEPTH, 'NV$^-$ (2 µm pitch,\nnot to lateral scale)', va='center', fontsize=7.5, color=COL['nv'])
y = 0.0
labels = []
for name, t in STACK:
    is_hbn = 'hBN' in name
    h = t if is_hbn else max(t, 0.9)  # draw sub-nm layers with a visible minimum height
    color = COL['hBN'] if is_hbn else (COL['chan'] if 'ABC' in name else COL['gate'])
    left, right = (8, 92) if is_hbn else ((15, 85) if 'ABC' in name else (20, 80))
    ax.add_patch(Rectangle((left, y), right - left, h, color=color, lw=0))
    labels.append((name, t, y + h / 2))
    y += h
for name, t, yc in labels:
    ax.annotate(f'{name} — {t:g} nm', xy=(92 if 'hBN' in name else 85, yc), xytext=(104, yc), va='center', fontsize=7.5,
                arrowprops=dict(arrowstyle='-', lw=.5, color='#555'), annotation_clip=False)
# contacts (each electrode contacted separately; Ti/Au 50 nm drawn truncated)
for xc, lab, yy in ((2, 'S', labels[3][2]), (89, 'D', labels[3][2])):
    ax.add_patch(Rectangle((xc, yy - 2.5), 9, 5, color=COL['au'], lw=0, zorder=3))
    ax.text(xc + 4.5, yy, lab, ha='center', va='center', fontsize=7, color='white', zorder=5)
# field arrows only between the gates
for xa in (32, 50, 68):
    ax.add_patch(FancyArrowPatch((xa, labels[5][2] - .6), (xa, labels[1][2] + .6), arrowstyle='-|>', mutation_scale=8, color='#1f6fb2', lw=1))
ax.text(50, labels[6][2], 'E ≈ 0.3 V/nm per inner hBN (ideal); screened below G$^-$', ha='center', va='center', fontsize=6.8, color='#1f6fb2')
ax.text(50, -3.2, 'G$^+$ and G$^-$ are contacted outside the channel area (not shown)', ha='center', fontsize=6.8, color='#555')
ax.annotate('', xy=(4, 0), xytext=(4, total), arrowprops=dict(arrowstyle='<->', lw=.7))
ax.text(3, total / 2, f'{total:.2f} nm', rotation=90, ha='right', va='center', fontsize=7.5)
ax.text(50, total + 3, 'MW line (Au coplanar waveguide) beside the stack, not inside it', ha='center', fontsize=7.2, color='#7a5b00')
ax.set_xlim(-6, 150); ax.set_ylim(-27, total + 6); ax.axis('off')
ax.set_title('Hybrid NV–ABC graphene stack, CQ-006 rev D — vertical scale true (nm), lateral schematic', fontsize=9)
fig.tight_layout(); fig.savefig(OUT / 'fig-hybrid-cross-section.svg'); plt.close(fig)

# top view to scale (um)
fig, ax = plt.subplots(figsize=(7.2, 4.4))
for k, (name, (L, W)) in enumerate(CHANNELS.items()):
    ox = k * 26
    ax.add_patch(Rectangle((ox - L / 2 - 1.5, -W / 2 - 1.5), L + 3, W + 3, color=COL['gate'], alpha=.18, lw=0))
    ax.add_patch(Rectangle((ox - L / 2, -W / 2), L, W, fill=False, lw=1.2, color=COL['chan']))
    ax.add_patch(Rectangle((ox - L / 2 - 4, -W / 2), 4, W, color=COL['au'], lw=0))
    ax.add_patch(Rectangle((ox + L / 2, -W / 2), 4, W, color=COL['au'], lw=0))
    for i in range(N_NV):
        for j in range(N_NV):
            px, py = ox + (i - 2) * PITCH, (j - 2) * PITCH
            ok = abs(px - ox) <= L / 2 and abs(py) <= W / 2
            ax.add_patch(Circle((px, py), .28, color=COL['nv'] if ok else 'white', ec=COL['nv'], lw=.8, zorder=4))
    n_in = v['channel'][name]['NV_sites_over_channel_of_25']
    ax.text(ox, -max(W, 8) / 2 - 3.2, f'{name}\n{n_in} of 25 NV sites under the channel', ha='center', va='top', fontsize=7.8)
    ax.add_patch(Rectangle((ox - 11, max(W, 8) / 2 + 2.2), 22, 1.2, color=COL['au'], lw=0))
ax.text(13, 10.4, 'Microwave line (indicative position)', ha='center', fontsize=7.5, color='#7a5b00')
ax.plot([-10, -6], [-10.5, -10.5], color='k', lw=2); ax.text(-8, -11.2, '4 µm', ha='center', va='top', fontsize=7.5)
ax.set_xlim(-14, 40); ax.set_ylim(-13.5, 12); ax.set_aspect('equal'); ax.axis('off')
ax.set_title('Top view to scale: 5 × 5 NV array, 2 µm pitch (8 µm span) vs channel geometry', fontsize=9)
fig.tight_layout(); fig.savefig(OUT / 'fig-hybrid-top-view.svg'); plt.close(fig)
