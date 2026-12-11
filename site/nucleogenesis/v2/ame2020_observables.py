#!/usr/bin/env python3
"""Derive Sn, S2n and Qalpha in MeV from evaluated AME2020 atomic mass excesses."""
import argparse
import csv
import math
from pathlib import Path

def parse(raw):
    rows = {}
    for line in raw.decode("ascii").splitlines():
        try:
            n,z,a = (int(line[i:j]) for i,j in ((4,9),(9,14),(14,19)))
            s,u = line[28:42].strip(),line[42:54].strip()
            if a != n+z or a < 1 or "#" in s or "#" in u:
                continue
            m,unc = float(s),float(u)
            if not (math.isfinite(m) and math.isfinite(unc)):
                continue
        except ValueError:
            continue
        if (z,n) in rows:
            raise ValueError("Duplicate nuclide")
        rows[z,n] = m
    return rows

def derive(rows):
    mn,he = rows[0,1],rows[2,2]
    for (z,n),m in rows.items():
        if min(z,n)<1:
            continue
        d1,d2,da = (rows.get(k) for k in ((z,n-1),(z,n-2),(z-2,n-2)))
        yield [z,n,z+n,
               None if d1 is None else (d1+mn-m)/1000,
               None if d2 is None else (d2+2*mn-m)/1000,
               None if da is None else (m-da-he)/1000]

def self_test():
    r={(0,1):8000,(2,2):2000,(4,4):10000,(4,3):5000,(4,2):1000}
    x=next(x for x in derive(r) if x[:2]==[4,4])
    assert x==[4,4,8,3.0,7.0,6.0],x

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mass_file",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    self_test()
    with a.output.open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["Z","N","A","Sn_MeV","S2n_MeV","Qalpha_MeV"])
        for row in derive(parse(a.mass_file.read_bytes())):
            w.writerow(row[:3]+["" if x is None else f"{x:.8f}" for x in row[3:]])
