#!/usr/bin/env python3
"""AME2020 neutral-atom electron capture energy screen, not decay rates.
Run: python ec_energy_screen.py mass_1.mas20.txt > ec_energy_screen.csv
Source: https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt
No extrapolated masses, no excited-state or vacancy corrections.
Positive Q is necessary, not sufficient, for a neutral ground-state EC channel.
"""
import csv, math, sys
from pathlib import Path
def read_masses(path):
    masses={}
    for l in Path(path).read_text().splitlines():
        try:
            n,z,a=map(int,(l[4:9],l[9:14],l[14:19]))
            mass=float(l[28:42].strip())
        except ValueError:
            continue
        if n+z==a and a>0 and math.isfinite(mass):
            masses[z,a]=(n,l[20:23].strip(),mass)
    return masses
def rows(masses):
    for (z,a),(n,el,m) in masses.items():
        if z<2 or (z-1,a) not in masses:continue
        q=m-masses[z-1,a][2]
        yield z,a,n,el,q,'positive_Q_necessary_only' if q>0 else 'nonpositive_Q'
if __name__=='__main__':
    m=read_masses(sys.argv[1])
    if len(m)<2000:raise ValueError("Incomplete mass table")
    w=csv.writer(sys.stdout)
    w.writerow(['Z','A','N','symbol','neutral_ground_Q_EC_keV','status'])
    w.writerows(rows(m))
