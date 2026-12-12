"""Synthetic two-spin Lindblad reference, units radians and microseconds."""
import numpy as np
from scipy.linalg import expm
import json
I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1]); K=np.kron
psi=np.array([1,0,0,1])/np.sqrt(2); rho0=np.outer(psi,psi.conj())
def evolve(t,t2,J=0.03):
    H=J*K(Z,Z)/4
    L=-1j*(K(np.eye(4),H)-K(H.T,np.eye(4)))
    for A in (K(Z,I),K(I,Z)):
        L+=(K(A.conj(),A)-np.eye(16))/(2*t2)
    rho=(expm(t*L)@rho0.flatten(order='F')).reshape((4,4),order='F')
    assert np.isclose(np.trace(rho),1) and np.allclose(rho,rho.conj().T)
    assert np.linalg.eigvalsh(rho).min()>-1e-12
    c=2*abs(rho[0,3]); assert np.isclose(c,np.exp(-2*t/t2),atol=1e-12)
    q=lambda A: np.trace(rho@A).real
    c_tomo=0.5*np.hypot(q(K(X,X))-q(K(Y,Y)),q(K(X,Y))+q(K(Y,X)))
    assert np.isclose(c,c_tomo)
    return float(c),float(np.real(psi.conj()@rho@psi))
def run():
    rows=[]
    for t2 in (400,2440,4340):
        for t in (.01,.1,1,10):
            c,f=evolve(t,t2)
            for n in (1,10,30,100,1000,10000):
                rows.append(dict(T2_us=t2,delay_us=t,cycles=n,C=c,F=f,target_met=c>=.99999))
    return dict(synthetic=True,model='ideal Bell preparation, independent Markovian pure dephasing, fixed complete reset',rows=rows)
if __name__=='__main__': print(json.dumps(run(),indent=2))
