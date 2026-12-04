"""D.1 — Mathematical validation of the three C7 motors (MODEL, 0 prototypes).

Recomputes every number quoted on site/d1-validation.html from closed-form
expressions. Standard library only; the autograd check runs if PyTorch is
installed and is skipped otherwise.

Run:  python3 validation/d1_validation.py
"""
import math
from statistics import NormalDist

N = NormalDist()
D0 = 52070.0  # kHz nm^3  (52.07 MHz nm^3)


def J_signed(d_nm, theta_deg=0.0):
    """Secular dipolar coupling between two collinear-axis NVs, kHz."""
    th = math.radians(theta_deg)
    return D0 * (1 - 3 * math.cos(th) ** 2) / d_nm ** 3


def wilson(k, n, z=1.96):
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return c - h, c + h


def poisson_sf(k, lam):
    """P(X >= k) for X ~ Poisson(lam), exact."""
    cdf = sum(math.exp(i * math.log(lam) - lam - math.lgamma(i + 1)) for i in range(k))
    return 1 - cdf


def main():
    print("Motor 1 — vertical pair")
    for d in (5.0, 7.5, 10.0, 13.23, 15.0):
        J = abs(J_signed(d))
        print(f"  d = {d:5.2f} nm  |J| = {J:6.1f} kHz  d|J|/dd = {-3 * J / d:7.1f} kHz/nm")
    print(f"  d_max for |J| >= 45 kHz: {(2 * D0 / 45) ** (1 / 3):.2f} nm")
    for th in (0, 5, 10, 20, 30, 54.7356):
        print(f"  theta = {th:7.4f} deg  |J| = {abs(J_signed(7.5, th)):6.1f} kHz")
    for fwhm in (1.6, 3.55):
        s = math.sqrt(2) * fwhm / 2.355
        p_le = N.cdf((13.23 - 7.5) / s)
        p_69 = N.cdf(1.5 / s) - N.cdf(-1.5 / s)
        print(f"  FWHM {fwhm} nm: sigma_d = {s:.2f} nm, P(d<=13.23) = {p_le:.4f}, P(6<=d<=9) = {p_69:.3f}")
    for n, p, lab in ((164, 0.014, "Model B P_pair"), (164, 0.0081, "Model A P_usable"),
                      (529, 0.0081, "Model A P_usable"), (4624, 0.0081, "Model A"), (7901, 0.0081, "Model A")):
        m, sd, pge1 = n * p, math.sqrt(n * p * (1 - p)), 1 - (1 - p) ** n
        print(f"  {n:5d} sites, {lab}: mean {m:.2f} +/- {sd:.2f}, P(>=1) = {pge1:.4f}")
    print(f"  164 sites, Model B x anneal 0.85: {(1 - (1 - 0.014) ** 164) * 0.85:.3f}")
    print(f"  Wilson 95%: 2/164 = {wilson(2, 164)}, 4/529 = {wilson(4, 529)}")
    print(f"  Sites for a mean of 64 usable pairs: {64 / 0.0081:.0f}")
    lam = 7901 * 0.0081
    z = (63.5 - lam) / math.sqrt(lam)
    print(f"  P(>=64 | 7901 sites): normal approx {1 - N.cdf(z):.3f}, exact Poisson {poisson_sf(64, lam):.3f}")

    print("Motor 2 — orientation")
    print(f"  P(0,1,2 aligned) = {0.75**2:.4f}, {2*0.25*0.75:.4f}, {0.25**2:.4f}; P(>=1) = {1-0.75**2:.4f}")
    print(f"  angle [111]-[100] = {math.degrees(math.acos(1/math.sqrt(3))):.4f} deg; "
          f"<111>-<111> = {math.degrees(math.acos(-1/3)):.2f} deg (projection -1/3)")

    print("Motor 3 — charge")
    print(f"  k_rec/k_ion for NV- = 0.97: {0.97 / 0.03:.1f}")
    kT = 0.02585
    for a in (0.002, 0.005, 0.01, 0.02, 0.05):
        sg = lambda v: 1 / (1 + math.exp(-a * v / kT))
        print(f"  v9.2 P0: alpha = {a}: Vg_97 = {math.log(32.3) * kT / a:.1f} V, P(5 V) = {sg(5):.3f}, P(10 V) = {sg(10):.3f}")

    print("Track A sensitivity (B = 1.76 nT, SNR 5)")
    for sens in (4.9, 10, 25, 50, 100):
        t = (5 * sens / 1.76) ** 2
        print(f"  {sens:5.1f} nT/sqrt(Hz): {t/60:7.1f} min = {t/3600:6.2f} h")

    print("Ring object")
    print(f"  phase gamma*B*t (B = 1.76 nT, t = 100 us) = {2*math.pi*28e9*1.76e-9*100e-6:.3f} rad")
    print(f"  |J| at 1000 nm (1 um pitch) = {abs(J_signed(1000.0))*1e3:.3f} Hz")

    try:
        import torch
        d = torch.tensor(7.5, requires_grad=True, dtype=torch.float64)
        J = torch.abs(D0 * (1 - 3 * torch.cos(torch.tensor(0.0, dtype=torch.float64)) ** 2) / d ** 3)
        J.backward()
        print(f"Torch autograd: d|J|/dd = {d.grad.item():.1f} kHz/nm (analytic {-3*abs(J_signed(7.5))/7.5:.1f})")
    except ImportError:
        print("Torch autograd: skipped (PyTorch not installed)")


if __name__ == "__main__":
    main()
