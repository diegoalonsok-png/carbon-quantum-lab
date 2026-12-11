import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.optimize import brentq
from math import sin, cos, exp, log, atan, sqrt
import csv, sys
ALPHA=1/137.035999177
LAMBDA=386.15926764
MC2=510.99895069

def calculate(z,r0=1.2,profile='sphere',tol=2e-9,xmax=40):
    # Equal rms radius for uniform sphere and spherical surface shell
    R=r0*(2.5*z)**(1/3)/LAMBDA
    if profile=='shell': R*=sqrt(3/5)
    q=z*ALPHA; xmin=R*1e-6; xm=.15
    def V(x):
        if x>=R:return -q/x
        return -q/R if profile=='shell' else -q*(3-(x/R)**2)/(2*R)
    def angles(e,full=False):
        def rhs(t,y):
            x=exp(t); a=y[0]
            d=-sin(2*a)+x*(V(x)-e+cos(2*a))
            return [d,cos(2*a)+x*sin(2*a)] if full else [d]
        def go(a,b,th):
            sol=solve_ivp(rhs,(log(a),log(b)),[th,0] if full else [th],rtol=tol,atol=tol*.1,max_step=.06,dense_output=full)
            if not sol.success:raise RuntimeError(sol.message)
            return sol
        l=go(xmin,xm,atan((1-e+V(0))*xmin/3)); r=go(xmax,xm,-atan(sqrt((1-e)/(1+e))))
        return (l,r) if full else l.y[0,-1]-r.y[0,-1]
    lo=-1+1e-8; hi=1-1e-8
    if angles(lo)<0:return None
    e=brentq(angles,lo,hi,xtol=1e-11)
    l,r=angles(e,True)
    def measure(sol,a,b):
        t=np.linspace(log(a),log(b),2001); y=sol.sol(t); x=np.exp(t)
        rho=np.exp(2*(y[1]-sol.y[1,-1])); return x,rho,t
    x1,p1,t1=measure(l,xmin,R); x2,p2,t2=measure(l,R,xm); x3,p3,t3=measure(r,xm,xmax)
    inner=simpson(p1*x1,x=t1); total=inner+simpson(p2*x2,x=t2)+simpson(p3*x3,x=t3)
    x=np.concatenate([x1,x2,x3]); p=np.concatenate([p1,p2,p3]); mean=(simpson(p1*x1*x1,x=t1)+simpson(p2*x2*x2,x=t2)+simpson(p3*x3*x3,x=t3))/total
    return [z,profile,R*LAMBDA,e,inner/total,mean*LAMBDA,x[np.argmax(p)]*LAMBDA]

if __name__=='__main__':
    w=csv.writer(sys.stdout);w.writerow(['Z','profile','radius_fm','E_over_mc2','P_inside_charge_radius','mean_radius_fm','radial_mode_fm'])
    for z in [26,92,118,126,137,150,160,165,168,169,169.5]:
        for profile in ['sphere','shell']:
            a=calculate(z,profile=profile)
            if a:w.writerow(a);sys.stdout.flush()
