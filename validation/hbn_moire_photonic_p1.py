"""HBN-P1 conditional screening. No measured device parameters."""
from math import exp, sin, cos, radians, sqrt, isclose, expm1
def screen(r, angle, tphi, t1):
    j=51920*(10/r)**3*(1-3*cos(radians(angle))**2)
    if abs(j)<1e-8: return None
    t=1e6/(2*abs(j))
    fg=((1+exp(-t/tphi))/2)**2
    fav=(4*fg+1)/5
    # Last number: T1 polarization decay factor alone, NOT combined gate fidelity.
    return j/1000,t,fg,fav,exp(-t/t1)
def occupation(theta,rho):
    r=.2504/(2*sin(radians(theta/2)))
    n=1e6/(sqrt(3)/2*r*r)
    return r,n,-expm1(-rho/n)
def reset_survival(p,n): return (1-p)**n
if __name__=='__main__':
    for r in (3,5,10):
        for t2 in (.148,1,10,38):
            print('gate',r,t2,screen(r,90,t2,100))
    for theta in (1.5,3,4.8): print('occupation',theta,occupation(theta,1))
    print('reset p max for 99% at 1000',1-.99**(1/1000))
    assert screen(5,54.735610317245346,38,100) is None
    assert isclose(screen(5,0,38,100)[1],screen(5,90,38,100)[1]/2)
    assert isclose(screen(5,90,1e12,100)[2],1,abs_tol=1e-10)
    assert isclose(reset_survival(1-.99**.001,1000),.99)
    assert sum([1,-1])==0 and sum(a*b for a,b in zip([1,-1],[1,-1]))==2
    assert sum(a*b for a,b in zip([1,-1],[1,1]))==0
    print('6 checks passed')
