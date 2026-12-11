#!/usr/bin/env python3
"""Restricted ideal nuclear statistical equilibrium: n,p,d,alpha at Ye=0.5.
Not a full NSE network, reaction rates, stellar yield or cycle-count prediction.
Equal nucleon kinetic mass, ground-state degeneracies, no screening or degeneracy corrections.
Run: python light_nse.py > light_nse.csv
"""
import csv, math, sys
HBAR=1.054571817e-34
KB=1.380649e-23
MU=1.66053906660e-27
MEV=1.602176634e-13
BD=2.224566
BA=28.295674

def lse(v):
    m=max(v);return m+math.log(math.fsum(math.exp(x-m) for x in v))

def equilibrium(t9,rho):
    if t9<=0 or rho<=0:raise ValueError('positive temperature and density required')
    T=t9*1e9; nb=rho*1000/MU
    lam=math.sqrt(2*math.pi*HBAR**2/(MU*KB*T))
    q=math.log(nb*lam**3); kt=KB*T/MEV
    # y=log(z_p)=log(z_n), fugacity with rest mass removed.
    def logx(y):return [math.log(4)+y-q,math.log(6*2**1.5)+2*y+BD/kt-q,math.log(32)+4*y+BA/kt-q]
    lo=-max(100.,BA/kt+abs(q)+100.);hi=q-math.log(4)+1
    for _ in range(160):
        mid=(lo+hi)/2
        if lse(logx(mid))>0:hi=mid
        else:lo=mid
    y=(lo+hi)/2; xn,xd,xa=map(math.exp,logx(y))
    # Species phase-space occupancy per spin state n_i lambda_i^3 / g_i.
    occ=max(math.exp(y), math.exp(2*y+BD/kt),math.exp(4*y+BA/kt))
    assert abs(xn+xd+xa-1)<1e-10
    return [t9,rho,xn,xd,xa,occ]

if __name__=='__main__':
    w=csv.writer(sys.stdout);w.writerow(['T_GK','rho_g_cm3','X_free_nucleons','X_deuterium','X_alpha','max_phase_space_occupancy'])
    for rho in (1e4,1e6,1e8):
        rows=[equilibrium(t,rho) for t in (.5,1,2,3,4,5,6,7,8,9,10)]
        assert rows[0][4]>rows[-1][4]
        w.writerows(rows)
