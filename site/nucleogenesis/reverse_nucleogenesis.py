#!/usr/bin/env python3
"""Reverse nucleogenesis energy ledger. Standard library, not reaction rates.
python reverse_nucleogenesis.py mass_1.mas20.txt > reverse_nucleogenesis.csv
AME2020 evaluated masses, excluding extrapolated (#) entries.
"""
import csv, math, sys
from pathlib import Path
def read(path):
    m={}
    for l in Path(path).read_text().splitlines():
        try:
            n,z,a=map(int,(l[4:9],l[9:14],l[14:19]))
            s=float(l[28:42].strip())
        except ValueError:
            continue
        if n+z==a and a>0 and math.isfinite(s):
            m[z,a]=(n,l[20:23].strip(),s)
    return m
def be(z):
    # Total electron binding in MeV (AME2020 II: formula in eV).
    if z==1:return 13.598434/1e6
    if z==2:return 79.005/1e6
    return (14.4381*z**2.39+1.55468e-6*z**5.35)/1e6
def compute(m):
    h,ne,he=m[1,1][2],m[0,1][2],m[2,4][2]
    for (z,a),(n,el,s) in m.items():
        if z<1 or a<2:continue
        b=(z*h+n*ne-s)/1000-be(z)+z*be(1)
        def sep(dz,da,fragment):
            d=m.get((z-dz,a-da))
            if d is None:return None
            return (d[2]+fragment-s)/1000+be(z-dz)+be(dz)-be(z)
        yield [z,a,el,n,b,b/a,sep(0,1,ne),sep(1,1,h),sep(2,4,he),(a*h-s)/1000]
if __name__=="__main__":
    m=read(sys.argv[1]); rows=list(compute(m))
    assert len(rows)==2548, "Unexpected AME2020 selection"
    ag=next(r for r in rows if r[:2]==[47,107])
    assert abs(ag[4]-915.123529964273)<1e-8
    w=csv.writer(sys.stdout)
    w.writerow(["Z","A","symbol","N","nuclear_binding_MeV","binding_per_nucleon_MeV","Sn_MeV","Sp_MeV","Salpha_MeV","neutral_to_A_H_net_energy_MeV"])
    w.writerows(rows)
