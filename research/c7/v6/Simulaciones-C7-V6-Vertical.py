"""
C7 v6 — Motor vertical: pares verticales, J, yield, error budget
Seed fija 20261203 — MODEL, 0 prototipos
Corrige v5: J yield 22% lateral -> vertical con sigma_lat
tCZ = 1/(2J) en us, J en MHz -> 1/(2*J_MHz) = us
"""
import numpy as np
rng = np.random.default_rng(20261203)
D0 = 52.07 # MHz nm^3

def eval_vertical(sigma_lat, N=1000000):
    x = rng.normal(0, sigma_lat, N)
    y = rng.normal(0, sigma_lat, N)
    d = np.sqrt(7.5**2 + x**2 + y**2)
    J_MHz = D0 * 2 / d**3  # colinear theta=0, factor 2
    tCZ_us = 1/(2*J_MHz)  # us, porque 1/MHz = 1 us
    pass_mask = (J_MHz>=0.150)&(J_MHz<=0.400)
    return {
        'sigma_lat_nm': sigma_lat,
        'd_median_nm': float(np.median(d)),
        'J_median_kHz': float(np.median(J_MHz)*1000),
        'J_IQR_kHz': (float(np.percentile(J_MHz,25)*1000), float(np.percentile(J_MHz,75)*1000)),
        'pass_frac': float(pass_mask.mean()),
        'tCZ_median_us': float(np.median(tCZ_us)),
        'yield_effective': float(0.834 * pass_mask.mean() * 0.90),
    }

if __name__ == "__main__":
    for s in [1.0, 2.0, 2.5, 3.0, 4.4]:
        r = eval_vertical(s)
        print(f"sigma_lat={s} nm -> d_med={r['d_median_nm']:.2f} nm, J_med={r['J_median_kHz']:.0f} kHz, IQR {r['J_IQR_kHz'][0]:.0f}-{r['J_IQR_kHz'][1]:.0f} kHz, pass={r['pass_frac']*100:.1f}%, yield_eff={r['yield_effective']:.3f}, tCZ_med={r['tCZ_median_us']:.2f} us")
    base = 0.982*0.97*0.98*0.97*0.99
    print(f"\nError budget base 89.64% | con J-error 3% -> {base*0.97*100:.2f}% | 5% -> {base*0.95*100:.2f}% | 10% -> {base*0.90*100:.2f}%")
