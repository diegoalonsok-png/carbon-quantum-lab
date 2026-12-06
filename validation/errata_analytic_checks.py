#!/usr/bin/env python3
"""Supplementary arithmetic audit; no historical engine is imported or changed."""
import json, math
from statistics import NormalDist

D = 52.07
def tail(n, p, k):
    term = math.exp(n * math.log1p(-p))
    terms = [term]
    for i in range(1, k):
        term *= (n-i+1)*p/(i*(1-p))
        terms.append(term)
    return 1-math.fsum(terms)

def check(value, expected, tolerance):
    assert math.isclose(value, expected, rel_tol=0, abs_tol=tolerance), (value,expected)
    return value

def main():
    magic = math.degrees(math.acos(1/math.sqrt(3)))
    J = 2*D/7.5**3
    angle_window = [math.degrees(math.acos(math.sqrt((1+s*8/D)/3))) for s in (1,-1)]
    spreads = []
    for w in (1.6, 3.55):
        sd = math.sqrt(2)*w/(2*math.sqrt(2*math.log(2)))
        norm = NormalDist(7.5, sd)
        spreads.append(dict(FWHM_nm=w, sigma_nm=sd, p_6_to_9=norm.cdf(9)-norm.cdf(6), p_below_threshold=norm.cdf((2*D/.045)**(1/3))))
    out = dict(magic_angle_deg=check(magic,54.735610317,1e-8),
        tetrahedral_angle_deg=check(math.degrees(math.acos(-1/3)),109.471220634,1e-8),
        orientation_only_probability=check(2*.25*.75,.375,1e-12),
        collinear_J_kHz=check(J*1000,246.850370370,1e-8),
        ideal_ZZ_CZ_us=check(1/(2*J),2.025518533,1e-8),
        radius_nm=15/(2*math.sin(math.pi/8)),
        circumference_nm=check(2*math.pi*15/(2*math.sin(math.pi/8)),123.140658357,1e-8),
        angle_window_deg=angle_window,
        p_A_4624=check(tail(4624,.0081,64),.0000460266464,1e-10),
        p_B_4624=check(tail(4624,.014,64),.553620083701,1e-10),
        p_A_7901=check(tail(7901,.0081,64),.516731637626,1e-10),
        p_B_5311=tail(5311,.014,64), p_B_5312=tail(5312,.014,64),
        minimum_mean_64_A=math.ceil(64/.0081),
        charge_ratio=check(.97/.03,32.333333333,1e-8),
        charge_voltage_times_alpha_V=check(1.380649e-23*300/1.602176634e-19*math.log(.97/.03),.089864102587,1e-10),
        gaussian=spreads)
    assert out["p_B_5311"] < .9 <= out["p_B_5312"]
    print(json.dumps(out,indent=2))
if __name__ == "__main__":
    main()
