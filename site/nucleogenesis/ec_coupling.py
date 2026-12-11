#!/usr/bin/env python3
"""Frontier V: electron-nuclear coupling diagnostics, not physical decay rates.
Inputs: ec_energy_screen.csv and dirac_overlap.csv from Frontier IV and III.
Run: python ec_coupling.py --out coupling_results
Standard library only. Results are approximate, without uncertainty propagation
for AME masses or electronic binding models; not a classification of actual decay.
"""
import argparse
import csv
import json
import math
from pathlib import Path
ALPHA = 1/137.035999177
MC2_KEV = 510.99895069

def total_binding(z):
    """Neutral atom total electronic binding approximation, keV (AME2020 II)."""
    return (14.4381*z**2.39 + 1.55468e-6*z**5.35)/1000

def hydrogenlike_binding(z):
    """Point-Coulomb 1s Dirac binding, keV; not neutral K binding."""
    if not 0 < z*ALPHA < 1:
        raise ValueError("Point-Coulomb domain exceeded")
    return MC2_KEV*(1-math.sqrt(1-(z*ALPHA)**2))

def q_hlike(z, q_neutral):
    # H-like parent -> bare daughter, same ionic charge, no ambient electrons.
    return q_neutral + total_binding(z)-total_binding(z-1)-hydrogenlike_binding(z)

def mean_density(p, r):
    if not 0 <= p <= 1 or r <= 0:
        raise ValueError("Invalid overlap or radius")
    return p/(4*math.pi*r**3/3)

def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))

def write(path, rows):
    with open(path, "w", newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

def run(qpath, overlap_path, out):
    qrows=[]
    for r in read(qpath):
        z=int(r["Z"]); q=float(r["neutral_ground_Q_EC_keV"])
        qh=q_hlike(z,q)
        qrows.append({"Z":z,"A":int(r["A"]),"N":int(r["N"]),"symbol":r["symbol"],
                      "Q_neutral_keV":q,"Q_hlike_point_approx_keV":qh,
                      "correction_keV":qh-q,
                      "central_sign_change":int((q>0)!=(qh>0))})
    dens=[]
    for r in read(overlap_path):
        if r["profile"]!="sphere":continue
        p=float(r["P_inside_charge_radius"]); radius=float(r["radius_fm"])
        dens.append({"Z":float(r["Z"]),"radius_fm":radius,"P_inside":p,
                     "mean_density_fm_minus3":mean_density(p,radius)})
    ref=next(r["mean_density_fm_minus3"] for r in dens if r["Z"]==118)
    for r in dens:r["relative_to_Z118"]=r["mean_density_fm_minus3"]/ref
    assert len(qrows)==2249 and len(dens)==11
    # Published GSI 140Pr partial decay constants; independent uncertainty approximation.
    h,dh,he,dhe=.00219,.00006,.00147,.00007
    ratio=h/he
    stats={"pairs":len(qrows),"neutral_positive":sum(r["Q_neutral_keV"]>0 for r in qrows),
           "Hlike_positive":sum(r["Q_hlike_point_approx_keV"]>0 for r in qrows),
           "central_sign_changes":sum(r["central_sign_change"] for r in qrows),
           "Pr140_EC_ratio_Hlike_He_like":ratio,
           "ratio_uncertainty_independent":ratio*math.hypot(dh/h,dhe/he),
           "density_ratio_169_5_to_118":dens[-1]["relative_to_Z118"]}
    assert math.isclose(q_hlike(67,2.831),-49.90962039626,abs_tol=1e-8)
    assert math.isclose(mean_density(1,1),3/(4*math.pi))
    out.mkdir(parents=True,exist_ok=True)
    write(out/"charge_state_screen.csv",qrows)
    write(out/"mean_density.csv",dens)
    (out/"summary.json").write_text(json.dumps(stats,indent=2)+"\n")
    print(json.dumps(stats,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--q",type=Path,default=Path("ec_energy_screen.csv"))
    p.add_argument("--overlap",type=Path,default=Path("dirac_overlap.csv"))
    p.add_argument("--out",type=Path,default=Path("coupling_results"))
    a=p.parse_args();run(a.q,a.overlap,a.out)
