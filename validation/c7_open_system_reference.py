"""C7 reference study: hypothetical noise, not a full device simulation.
Run with NumPy and SciPy. Frequencies in MHz, times in microseconds.
No calibrated charge kinetics, control sequence, or experimental data.
"""
import json
import numpy as np
import scipy
from scipy.linalg import expm
from numpy.polynomial.hermite import hermgauss
from itertools import combinations

I=np.eye(2); X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]); A=np.array([[0,1],[0,0]],complex)
K=np.kron; I4=np.eye(4); J=.055; t=1/(2*J)

def super_u(u): return K(u.conj(),u)
def dissipator(a):
    b=a.conj().T@a
    return K(a.conj(),a)-.5*(K(I4,b)+K(b.T,I4))
def channel(T2,T1,sigma,eps):
    # T2 denotes Markovian coherence, separate quasi-static frequency offsets.
    z=[K(Z,I),K(I,Z)]; aa=[K(A,I),K(I,A)]
    h0=2*np.pi*J*K(Z,Z)/4
    ideal=super_u(expm(-1j*h0*t))
    gphi=1/T2-1/(2*T1)
    assert gphi>=0
    D=sum(gphi/2*dissipator(v) for v in z)+sum(dissipator(v)/T1 for v in aa)
    nodes,weights=hermgauss(7); weights/=np.sqrt(np.pi)
    C=np.zeros((16,16),complex)
    for a,wa in zip(nodes,weights):
        for b,wb in zip(nodes,weights):
            h=h0+np.pi*np.sqrt(2)*sigma*(a*z[0]+b*z[1])
            L=-1j*(K(I4,h)-K(h.T,I4))+D
            C+=wa*wb*expm(L*t)
    # Illustrative residual coherent X overrotation, not a simulated pulse sequence.
    C=super_u(expm(-1j*eps*(K(X,I)+K(I,X))/2))@C
    tr=I4.reshape(-1,order='F')
    assert np.max(np.abs(tr@C-tr))<1e-10
    F=(np.trace(ideal.conj().T@C).real+4)/20
    assert -1e-10<=F<=1+1e-10
    return float(F)

def four_spin():
    # Full electronic spin-1 Hamiltonian, not including nuclei, dynamics or noise.
    s=1/np.sqrt(2); S=[np.array([[0,s,0],[s,0,s],[0,s,0]],complex),np.array([[0,-1j*s,0],[1j*s,0,-1j*s],[0,1j*s,0]],complex),np.diag([1.,0.,-1.])]
    n=np.array([[1,1,1],[1,-1,-1],[1,1,1],[1,-1,-1]],float)/np.sqrt(3)
    r=np.array([[0,0,0],7.5*n[0],[20,0,0],np.array([20,0,0])+7.5*n[0]])
    def embed(m,i):
        out=np.array([[1.]])
        for k in range(4): out=K(out,m if i==k else np.eye(3))
        return out
    H=np.zeros((81,81),complex); P=np.array([[1.]]); moments=[]
    for i in range(4):
        ns=sum(n[i,k]*S[k] for k in range(3)); h=2870*ns@ns+28.025*3*sum(n[0,k]*S[k] for k in range(3))
        _,v=np.linalg.eigh(h); q=v[:,:2]; P=K(P,q); H+=embed(h,i)
        moments.append(np.array([np.vdot(q[:,1],op@q[:,1]).real-np.vdot(q[:,0],op@q[:,0]).real for op in S]))
    links=[]
    for i,j in combinations(range(4),2):
        dr=r[j]-r[i]; d=np.linalg.norm(dr); u=dr/d; T=np.eye(3)-3*np.outer(u,u)
        for a in range(3):
            for b in range(3): H+=52.07/d**3*T[a,b]*(embed(S[a],i)@embed(S[b],j))
        links.append(dict(pair=[i,j],distance_nm=float(d),projected_diagonal_J_kHz=float(1000*52.07/d**3*(moments[i]@T@moments[j]))))
    assert np.allclose(H,H.conj().T,atol=1e-10) and np.allclose(P.conj().T@P,np.eye(16))
    # Matrix projection only; not a dressed four-qubit dynamical fidelity calculation.
    return dict(dimension=81,projected_dimension=16,hermiticity_error=float(np.max(np.abs(H-H.conj().T))),links=links)

def main():
    assert abs(channel(1e20,1e20,0,0)-1)<1e-10
    c=np.exp(-t/650); analytic=(4*((1+c)/2)**2+1)/5
    assert abs(channel(650,1e20,0,0)-analytic)<1e-10
    rows=[dict(T2_us=T2,T1_us=5000,sigma_detuning_kHz=sigma*1000,pulse_overrotation_rad=.02,F_avg=channel(T2,5000,sigma,.02)) for T2 in [100,300,650] for sigma in [0,.005,.02]]
    print(json.dumps(dict(status='MODEL: uncalibrated effective two-qubit noise sweep; four-spin static electronic Hamiltonian only',numpy=np.__version__,scipy=scipy.__version__,J_kHz=55,t_CZ_us=t,checks=['noiseless identity','analytic pure dephasing','trace preservation','four-spin Hermiticity and projection'],scenarios=rows,four_spin=four_spin()),indent=2))
if __name__=='__main__': main()
