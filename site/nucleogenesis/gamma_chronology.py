#!/usr/bin/env python3
"""MCNDA radioisotope benchmark; homogeneous closed reservoir, not a Galaxy fit.
Flux convention: mean of Fe-60 lines / Al-26 1809 keV line, unit branching.
Time unit Myr. Source rates are independent historic model inputs, not fitted.
"""
import csv, math, sys
from scipy.integrate import solve_ivp
LA=math.log(2)/.717
LF=math.log(2)/2.62
QA,QF=2.0,.75  # solar masses/Myr, Timmes et al. (1995)
SA,SF=1.0,.4
OBS,SOBS=.184,.042 # Wang et al. (2020), parameterized morphology
RINF=(QF/60)/(QA/26)
SRINF=RINF*math.hypot(SF/QF,SA/QA) # first-order, unknown covariance assumed zero

def response(t,lam,escape=0):
    k=lam+escape
    return -math.expm1(-k*t)*lam/k

def model(t,escape=0):
    return RINF*response(t,LF,escape)/response(t,LA,escape)

def integrate(t,escape=0):
    sol=solve_ivp(lambda _,y:[QA-(LA+escape)*y[0],QF-(LF+escape)*y[1]],(0,t),[0.,0.],rtol=1e-11,atol=1e-12)
    assert sol.success
    a,f=sol.y[:,-1]
    return (LF*f/60)/(LA*a/26)

def rows():
    for esc in (0.,.1,1.):
        for t in (.1,1.,3.,5.,10.,20.,50.):
            r=model(t,esc); num=integrate(t,esc)
            assert abs(r-num)<1e-10
            factor=r/RINF
            sr=SRINF*factor
            z=(r-OBS)/math.hypot(sr,SOBS)
            yield (esc,t,r,num,abs(r-num),sr,z,OBS/factor)
if __name__=='__main__':
    print('steady',RINF,SRINF,'residual', (RINF-OBS)/math.hypot(SRINF,SOBS),file=sys.stderr)
    w=csv.writer(sys.stdout,lineterminator='\n');w.writerow(('escape_per_Myr','time_Myr','gamma_ratio','ode_ratio','abs_difference','source_sigma_linear','residual_combined_sigma','required_source_number_ratio_central'));w.writerows(rows())
