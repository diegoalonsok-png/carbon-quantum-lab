#!/usr/bin/env python3
"""Distribution of |J| for v5 (isotropic sigma_d = 4.4 nm) and v6 vertical delta-doped pairs (collinear axes).
v6 uses the author's parameterisation: relative z ~ N(7.5, sigma_z), lateral offset per axis ~ N(0, 2 sigma_lat^2).
Two v6 cases: the author's intermediate case (sigma_z = 0.8 nm) and the measured delta-layer width
(FWHM 3.55 nm per layer -> relative sigma_z = 2.13 nm). Pass fractions are printed in the legend from the same samples.
All MODEL. Seed 20261203. Output: validation/results/fig-J-distribution-v6.svg/.pdf"""
import math, pathlib, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT = pathlib.Path(__file__).resolve().parent / 'results'
D0, N = 52.07e3, 2_000_000
def v5():
    r = np.random.default_rng(20261203); d = np.clip(r.normal(7.5, 4.4, N), 0.5, None); return 2 * D0 / d ** 3
def v6(sz, sl):
    r = np.random.default_rng(20261203); z = np.clip(r.normal(7.5, sz, N), 0.5, None)
    dx, dy = r.normal(0, math.sqrt(2) * sl, N), r.normal(0, math.sqrt(2) * sl, N); d2 = z ** 2 + dx ** 2 + dy ** 2
    return D0 * np.abs(1 - 3 * z ** 2 / d2) / d2 ** 1.5
frac = lambda J: 100 * ((J >= 150) & (J <= 400)).mean()
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
fig, ax = plt.subplots(figsize=(6.8, 3.2))
ax.axvspan(150, 400, color='#e7f4ea'); ax.axvline(150, color='#2f6b3a', lw=.7, ls='--'); ax.axvline(400, color='#2f6b3a', lw=.7, ls='--')
bins = np.linspace(0, 700, 71)
for J, lab, c in ((v5(), r'v5 isotropic, $\sigma_d=4.4$ nm', '#b2182b'),
                  (v6(0.8, 2.5), r'v6 vertical, $\sigma_z=0.8$, $\sigma_{\rm lat}=2.5$ nm', '#2166ac'),
                  (v6(3.55 / (2 * math.sqrt(2 * math.log(2))) * math.sqrt(2), 2.5), r'v6 vertical, measured layer width ($\sigma_z=2.1$ nm)', '#444444')):
    ax.hist(J, bins=bins, density=True, histtype='step', lw=1.3, color=c, label=f'{lab}: {frac(J):.1f}% in window')
ax.set_xlim(0, 700); ax.set_xlabel('|J| (kHz)'); ax.set_ylabel('probability density (kHz$^{-1}$)')
ax.legend(frameon=False, fontsize=7.5, loc='upper right'); ax.text(275, ax.get_ylim()[1] * .02, '150–400 kHz', ha='center', color='#2f6b3a', fontsize=7.5)
fig.tight_layout()
for ext in ('svg', 'pdf'): fig.savefig(OUT / f'fig-J-distribution-v6.{ext}')
