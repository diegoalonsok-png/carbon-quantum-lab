"""Conditional two-spin screening, not a microscopic or experimental model."""
import numpy as np
from scipy.linalg import expm
from math import sin,cos,radians,sqrt,pi,expm1
I=np.eye(2); Z=np.diag([1.,-1.]); X=np.array([[0.,1.],[1.,0.]])
SM=np.array([[0.,1.],[0.,0.]])
K=np.kron; I4=np.eye(4); ZZ=K(Z,Z)
psi=np.ones(4)/2; rho0=np.outer(psi,psi)
def dipolar(r,beta): return 51920*(10/r)**3*(1-3*cos(radians(beta))**2)
def simulate(r,beta,t1,t2):
    if min(r,t1,t2)<=0 or t2>2*t1: raise ValueError('Require r,T1,T2>0 and T2<=2*T1')
    j=dipolar(r,beta)/1e6
    if abs(j)<1e-12: return None
    t=1/(2*abs(j)); H=2*pi*j*ZZ/4
    L=-1j*(K(I4,H)-K(H.T,I4))
    gamma_phi=1/t2-1/(2*t1)
    for A,rate in [(SM,1/(2*t1)),(SM.T,1/(2*t1)),(Z,gamma_phi/2)]:
        for B in (K(A,I),K(I,A)):
            C=B.conj().T@B
            L+=rate*(K(B.conj(),B)-.5*K(I4,C)-.5*K(C.T,I4))
    S=expm(L*t); U=expm(-1j*H*t); target=U@psi
    rho=(S@rho0.flatten(order='F')).reshape((4,4),order='F')
    f=float(np.real(target.conj()@rho@target))
    fav=float((np.trace(K(U.conj(),U).conj().T@S).real+4)/20)
    assert abs(np.trace(rho)-1)<1e-10 and np.min(np.linalg.eigvalsh(rho))>-1e-10
    return t,f,fav

def pitch(theta): return .2504/(2*sin(radians(theta/2)))
def occupancy(theta,density):
    n=1e6/(sqrt(3)/2*pitch(theta)**2)
    return n,-expm1(-density/n)
def pairs_per_um2(density,rlo=3,rhi=10): return .5*density**2*pi*(rhi*rhi-rlo*rlo)*1e-6

def optical_ratio(m=1,budget=.001): return sqrt(m/budget-1)/2

def interface_proxy(theta,z_nm,amplitude_v=.1):
    # Laplace solution for a prescribed single Fourier component, not self-consistent relaxation.
    return amplitude_v*np.exp(-4*pi*z_nm/(sqrt(3)*pitch(theta)))
if __name__=='__main__':
    for r in (3,5,10):
        for t2 in (.148,1,10,38): print(r,t2,simulate(r,90,100,t2))
    print('T1 sensitivity',[(x,simulate(3,90,x,10)) for x in (18,100)])
    print('occupation',occupancy(3,1),'pairs/um2',pairs_per_um2(1))
    print('optical',optical_ratio(),optical_ratio(1000))
    print('interface',[(a,interface_proxy(a,1)) for a in (1,3,5)])
    assert simulate(5,54.735610317245346,100,38) is None
    assert np.isclose(simulate(5,0,100,38)[0],simulate(5,90,100,38)[0]/2)
    assert np.isclose(simulate(3,90,1e12,1e12)[1],1)
    assert np.isclose(simulate(3,90,1e12,38)[1],((1+np.exp(-simulate(3,90,1e12,38)[0]/38))/2)**2)
    assert np.isclose(1/(1+4*optical_ratio()**2),.001)
    print('5 explicit tests + density-matrix checks passed')
