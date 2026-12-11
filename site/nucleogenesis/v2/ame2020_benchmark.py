#!/usr/bin/env python3
"""AME2020 nuclear binding-energy exploratory benchmark; requires numpy.
Run: python ame2020_benchmark.py mass_1.mas20.txt
Official source: https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt
OpenMC copy: https://github.com/openmc-dev/openmc/blob/develop/openmc/data/mass_1.mas20.txt
Source blob: ce12b2c4a574ecbe64344d03d7e5183f8dcab143
Refs: doi:10.1088/1674-1137/abddb0; doi:10.1088/1674-1137/abddaf
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np

MAGIC = (2, 8, 20, 28, 50, 82, 126)
NOBLE = (2, 10, 18, 36, 54, 86, 118)
def electronic_binding(z):
    """Total atomic electronic binding, MeV; AME2020 II eq. 2."""
    return (14.4381*z**2.39 + 1.55468e-6*z**5.35)/1e6

def proximity(x, centers):
    return math.exp(-min(abs(x-m) for m in centers)/3)

def parse(raw):
    rows, estimated, excluded, seen = [], 0, 0, set()
    for line in raw.decode("ascii").splitlines():
        try:
            n, z, a = (int(line[i:j]) for i,j in ((4,9),(9,14),(14,19)))
        except ValueError:
            continue
        s, u = line[28:42].strip(), line[42:54].strip()
        if a != n+z or a < 1 or not s:
            continue
        if (z,n) in seen:
            raise ValueError("Duplicate nuclide")
        seen.add((z,n))
        if "#" in s or "#" in u:
            estimated += 1
            continue
        try:
            mass, uncertainty = float(s), float(u)
        except ValueError:
            excluded += 1
            continue
        if a < 16 or n < 1 or z < 1 or not math.isfinite(mass) or not math.isfinite(uncertainty):
            excluded += 1
            continue
        # Mass excesses in keV; subtract electron binding from atomic proxy.
        y = (z*7288.971064 + n*8071.31806 - mass)/1000 - electronic_binding(z) + z*13.598434/1e6
        pair = (1 if n%2 == 0 else -1) if n%2 == z%2 else 0
        f = [a, -a**(2/3), -z*(z-1)/a**(1/3), -(n-z)**2/a, pair/math.sqrt(a),
             proximity(z,MAGIC), proximity(n,MAGIC),
             next(i+1 for i,v in enumerate(NOBLE) if z<=v), proximity(z,NOBLE),
             z/100, (z/100)**2]
        rows.append((z, y, f))
    if len(seen) < 3000 or len(rows) < 2000:
        raise ValueError("Incomplete AME2020 table")
    return rows, estimated, excluded

def run(raw):
    rows, estimated, excluded = parse(raw)
    z = np.array([r[0] for r in rows])
    y = np.array([r[1] for r in rows])
    x = np.array([r[2] for r in rows])
    models = {"liquid_drop": list(range(5)), "nuclear_shell": list(range(7)),
              "electronic_indicators": list(range(9)),
              "smooth_Z_control": list(range(7))+[9,10]}
    scores = {}
    for name, cols in models.items():
        xx = x[:,cols]
        se, folds = 0., []
        for i in range(5):
            lo, hi = i*int(z.max())//5+1, (i+1)*int(z.max())//5
            test = (z>=lo)&(z<=hi)
            scale = np.sqrt(np.mean(xx[~test]**2,axis=0))
            if np.any(scale == 0) or not test.any():
                raise ValueError("Invalid fold")
            c, _, rank, _ = np.linalg.lstsq(xx[~test]/scale,y[~test],rcond=None)
            if rank != len(cols):
                raise ValueError("Rank deficient")
            err = y[test] - (xx[test]/scale)@c
            fold_se = float(err@err)
            se += fold_se
            folds.append({"z_min":lo,"z_max":hi,"n":int(test.sum()),"rmse_MeV":math.sqrt(fold_se/int(test.sum()))})
        scores[name] = {"rmse_MeV":math.sqrt(se/len(y)),"folds":folds}
    return {"source_sha256":hashlib.sha256(raw).hexdigest(),"n":len(rows),
            "estimated_excluded":estimated,"other_excluded":excluded,"models":scores,
            "uranium_total_electronic_binding_keV":1000*electronic_binding(92),
            "uranium_minus_protactinium_electronic_binding_keV":1000*(electronic_binding(92)-electronic_binding(91))}
if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mass_file",type=Path)
    args = p.parse_args()
    print(json.dumps(run(args.mass_file.read_bytes()),indent=2))
