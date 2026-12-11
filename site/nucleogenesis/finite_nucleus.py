#!/usr/bin/env python3
"""Finite uniform-charge nucleus: radial Dirac 1s shooting.
Exploratory external-field one-electron model, not nuclear stability or QED.
Dependencies: scipy, numpy. Run: python finite_nucleus.py > finite_nucleus.csv
Continuous Z is a model parameter; A=2.5 Z is an illustrative radius proxy.
"""
import csv
import sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from math import sqrt, log, exp, sin, cos, atan
ALPHA=1/137.035999177
LAMBDA=386.15926764 # reduced Compton wavelength, fm
MC2=510.99895069 # keV

def solve(z, r0=1.2, mass_ratio=2.5, tol=2e-9):
    if not 26<=z<=175 or r0<=0 or mass_ratio<=0:
        raise ValueError("Tested domain: 26<=Z<=175, positive radius parameters")
    R=r0*(mass_ratio*z)**(1/3)/LAMBDA
    q=z*ALPHA
    def potential(x):
        return -q/x if x>=R else -q/(2*R)*(3-(x/R)**2)
    xm=0.15
    xmin=R*1e-5
    xmax=40
    def angle(e):
        def rhs(t,y):
            x=exp(t); th=y[0]
            return [-sin(2*th)+x*(potential(x)-e+cos(2*th))]
        ini=atan((1-e+potential(0))*xmin/3)
        end=-atan(sqrt((1-e)/(1+e)))
        def prop(a,b,y):
            sol=solve_ivp(rhs,(log(a),log(b)),[y],rtol=tol,atol=tol*.1,max_step=.08)
            if not sol.success:
                raise RuntimeError(sol.message)
            return sol.y[0,-1]
        return prop(xmin,xm,ini)-prop(xmax,xm,end)
    lo,hi=-1+1e-8,1-1e-8
    fl,fh=angle(lo),angle(hi)
    if fl<0: return None # ground-state crossing; not a resonance calculation
    if fh>0: raise RuntimeError((z,fl,fh))
    return brentq(angle,lo,hi,xtol=1e-10)

def critical_bracket(r0):
    lo,hi=165.,175.
    assert solve(lo,r0) is not None and solve(hi,r0) is None
    for _ in range(9):
        mid=(lo+hi)/2
        if solve(mid,r0) is None:hi=mid
        else:lo=mid
    return lo,hi

if __name__=='__main__':
    w=csv.writer(sys.stdout)
    w.writerow(['Z','r0_fm','E_over_mc2','binding_keV','status'])
    for z in [26,92,118,126,137,138,150,160,165,166,167,168,169,169.5,169.7,169.8,170,172,173,175]:
        e=solve(z)
        w.writerow([z,1.2,e,None if e is None else (1-e)*MC2,'below_continuum_crossing' if e is not None else 'no_1s_gap_root_in_scan'])
    for r0 in [1.1,1.2,1.3]:
        print('critical bracket',r0,critical_bracket(r0),file=sys.stderr)
