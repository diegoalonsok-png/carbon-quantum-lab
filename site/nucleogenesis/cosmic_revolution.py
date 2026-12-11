#!/usr/bin/env python3
"""Exploratory cosmological processing integral, not a nuclear cycle counter.
Madau & Dickinson 2014 SFR fit; flat matter+Lambda approximation.
Standard library only. Run: python cosmic_revolution.py
References: 10.1146/annurev-astro-081811-125615; 10.1051/0004-6361/201833910;
10.1086/178173 (FIRAS). CMB bound applies only to small pure y-type distortion.
"""
import math
import csv
import sys
G=6.67430e-11
MPC=3.085677581491367e22
MS=1.98847e30
YR=31557600
H0=67.4*1000/MPC
OM=.315
OB=.0493
RHO=OB*3*H0**2/(8*math.pi*G)
RHO_MS=RHO*MPC**3/MS
def integrand(z):
    a=1+z
    sfr=.015*a**2.7/(1+(a/2.9)**5.6)
    return sfr/(H0*YR*a*math.sqrt(OM*a**3+1-OM))
def integrate(zmax,n=20000):
    dz=zmax/n
    return dz*(.5*integrand(0)+sum(integrand(j*dz) for j in range(1,n))+.5*integrand(zmax))
def cmb_budget():
    baryons=RHO/1.6605390666e-27
    u=7.5657e-16*2.7255**4
    ev=u/baryons/1.602176634e-19
    return ev,4*1.5e-5*ev
if __name__=="__main__":
    w=csv.writer(sys.stdout)
    w.writerow(["z_upper","formed_stellar_mass_Msun_cMpc3","mass_ratio_to_baryons"])
    for z in (0,1,2,5,10,20):
        i=integrate(z)
        w.writerow([z,i,i/RHO_MS])
    assert abs(integrate(20)/RHO_MS-.12964593670544777)<1e-8
    print("CMB eV per baryon, conditional pure-y budget eV per baryon:",cmb_budget(),file=sys.stderr)
