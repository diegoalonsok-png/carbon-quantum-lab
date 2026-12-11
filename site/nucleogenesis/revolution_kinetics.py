#!/usr/bin/env python3
"""Conditional stellar recycling model; no inferred cosmic nuclear cycle count."""
import math, csv, sys
from scipy.integrate import quad, solve_ivp
G=6.67430e-11; MPC=3.085677581491367e22; MS=1.98847e30; YR=31557600
H0=67.4; OM=.315; OB=.0493
H=H0*1000/MPC; RB=OB*3*H**2/(8*math.pi*G)*MPC**3/MS

def sfr(z):
    x=1+z
    return .015*x**2.7/(1+(x/2.9)**5.6)
def integrand(z):
    x=1+z
    return sfr(z)/(H*YR*x*math.sqrt(OM*x**3+1-OM)*RB)
def power_integral(l,h,p):
    return (h**(p+1)-l**(p+1))/(p+1)
def imf(lo,hi):
    return power_integral(lo,hi,-2.35)/power_integral(.1,100,-1.35)
def model(s,k,p=.01):
    a=p*k/(-math.expm1(-k*s)); b=k-a
    assert 0<=a<=1 and b>=0
    c=b*(a/k)*(s+math.expm1(-k*s)/k)
    def ode(x,y): return [a*(1-y[0])-b*y[0], b*y[0]]
    y=solve_ivp(ode,(0,s),[0,0],rtol=1e-11,atol=1e-13).y[:,-1]
    assert abs(y[0]-p)<1e-10 and abs(y[1]-c)<1e-10
    assert c+p<=s+1e-12
    return a,b,c

def run():
    s=quad(integrand,0,20,epsabs=1e-12)[0]
    w=csv.writer(sys.stdout); w.writerow(['exposure','target_complex_fraction','k','alpha','beta','mean_completed_cycles'])
    for k in [.1,1,5,10,20,50,90]:
        a,b,c=model(s,k);w.writerow([s,.01,k,a,b,c])
    # IMF based prediction vs external PTF and SDSS rates. No fit to SN data.
    print('S',s,file=sys.stderr)
    for z,obs,lo,hi in [(.028,9.10e-5,1.27e-5,1.56e-5),(.072,1.06e-4,.19e-4,.19e-4)]:
        scale=(H0/70)**3; obs*=scale;lo*=scale;hi*=scale
        for upper in [40,100]:
            pred=imf(8,upper)*sfr(z)
            print('CCSN',z,upper,pred,obs,lo,hi,(pred-obs)/(hi if pred>obs else lo),file=sys.stderr)
    u=7.5657e-16*2.7255**4; nb=OB*3*H**2/(8*math.pi*G)/1.6605390666e-27
    budget=4*1.5e-5*u/nb/1.602176634e-19
    weighted=quad(lambda z:integrand(z)/(1+z),0,20,epsabs=1e-12)[0]
    print('CMB',budget,weighted,'eps_f_product_upper_eV',budget/weighted,file=sys.stderr)
if __name__=='__main__':run()
