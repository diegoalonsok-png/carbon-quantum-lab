#!/usr/bin/env python3
"""Hydrogen-like point-nucleus Bohr velocity scale and Dirac energies.
Not velocities of neutral atoms; no finite size, recoil, screening or QED."""
import argparse
import csv
import math
ALPHA = 1/137.035999177
C = 299792.458
MC2 = 510998.95069

def calculate(z, n=1, k=1):
    if not (1 <= z <= 118 and 1 <= k <= n <= 7):
        raise ValueError("Require 1 <= Z <= 118 and 1 <= |kappa| <= n <= 7")
    x = z*ALPHA
    beta = x/n
    t = x/(n-k+math.sqrt(k*k-x*x))
    s = math.sqrt(1+t*t)
    b = MC2*t*t/(s*(s+1))
    nr = MC2*beta**2/2
    return z,n,k,beta,beta*C,nr,b,b-nr

def self_test():
    assert abs(calculate(1)[6]-13.6059)<.001
    assert abs(calculate(92)[3]-.671356)<.00001
    assert all(0<calculate(z)[3]<1 for z in range(1,119))
    assert all(calculate(z)[6]>=calculate(z)[5] for z in range(1,119))
    assert calculate(92,2,1)[6]>calculate(92,2,2)[6]
    assert calculate(92,2,2)[3]==calculate(92,2,1)[3]
    print("6 numerical sanity checks passed")

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n",type=int,default=1)
    p.add_argument("--k",type=int,default=1)
    p.add_argument("--out",default="electronic_velocity.csv")
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test: self_test()
    with open(a.out,"w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["Z","n","k_abs","bohr_beta","velocity_scale_km_s","bohr_binding_eV","dirac_binding_eV","delta_eV"])
        w.writerows(calculate(z,a.n,a.k) for z in range(1,119))
