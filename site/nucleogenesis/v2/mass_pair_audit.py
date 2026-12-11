"""Audit AME2020 pair availability, with no model fitting.
Usage: python mass_pair_audit.py mass_1.mas20.txt
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

def audit(raw):
    rows = {}
    for line in raw.decode("ascii").splitlines():
        try:
            n,z,a = (int(line[i:j]) for i,j in ((4,9),(9,14),(14,19)))
            s,u = line[28:42].strip(),line[42:54].strip()
            if a != n+z or a < 1 or "#" in s or "#" in u:
                continue
            mass,unc = float(s),float(u)
            if not (math.isfinite(mass) and math.isfinite(unc)):
                continue
        except ValueError:
            continue
        if (z,n) in rows:
            raise ValueError("Duplicate nuclide")
        rows[z,n] = mass
    pairs = {name:sum((z-dz,n-dn) in rows for z,n in rows)
             for name,dz,dn in (("Sn",0,1),("S2n",0,2),("Qalpha",2,2))}
    return {"source_sha256":hashlib.sha256(raw).hexdigest(),
            "source_bytes":len(raw),"evaluated_records":len(rows),
            "available_pairs":pairs}

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mass_file",type=Path)
    args=parser.parse_args()
    print(json.dumps(audit(args.mass_file.read_bytes()),indent=2))
