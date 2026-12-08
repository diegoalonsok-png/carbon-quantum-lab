"""HBN-P0 conditional screening, not physical validation. Python 3, no dependencies."""
from math import sin, radians, exp, sqrt, isclose

def model(theta_deg, t2_us=38.0):
    assert 0 < theta_deg < 180 and t2_us > 0
    r = 0.2504/(2*sin(radians(theta_deg/2)))
    j = 51920*(10/r)**3
    t = 1e6/(2*j)
    f = ((1+exp(-t/t2_us))/2)**2
    return r, j/1000, t, f

def detuning_ratio(m, budget=0.001):
    assert m >= 1 and 0 < budget < 1
    return sqrt(m/budget-1)/2

if __name__ == "__main__":
    print("theta_deg, pitch_nm, j_kHz, gate_us, graph_fidelity")
    for theta in (1, 1.5, 2, 3, 4.8):
        print(theta, *model(theta))
    for m in (1, 10, 100, 1000):
        print("neighbors", m, "required detuning/FWHM", detuning_ratio(m))
    for m in (1, 10, 100, 1000):
        assert isclose(m/(1+4*detuning_ratio(m)**2), 0.001)
    assert model(1)[3] < model(3)[3]
    assert isclose(model(3, 1e12)[3], 1, abs_tol=1e-10)
    print("6 numerical sanity checks passed")
