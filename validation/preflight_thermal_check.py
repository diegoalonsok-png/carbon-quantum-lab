import json, math
import numpy as np
import scipy
from scipy.constants import h,k,mu_0
from scipy.linalg import expm
from scipy.stats import binom
from numpy.polynomial.hermite import hermgauss
I=np.eye(2); X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]); A=np.array([[0,1],[0,0]],complex); K=np.kron; I4=np.eye(4); J=.055; t=1/(2*J)
ratio=math.exp(-h*2.87e9/(k*300))
def super_u(u): return K(u.conj(),u)
def dissipator(a):
    b=a.conj().T@a
    return K(a.conj(),a)-.5*(K(I4,b)+K(b.T,I4))
def channel(T2,T1,sigma,eps,thermal):
    z=[K(Z,I),K(I,Z)]; aa=[K(A,I),K(I,A)]
    h0=2*np.pi*J*K(Z,Z)/4; ideal=super_u(expm(-1j*h0*t))
    gphi=1/T2-1/(2*T1)
    down=1/(T1*(1+ratio)) if thermal else 1/T1; up=ratio*down if thermal else 0
    D=sum(gphi/2*dissipator(v) for v in z)+sum(down*dissipator(v)+up*dissipator(v.conj().T) for v in aa)
    nodes,weights=hermgauss(7); weights/=np.sqrt(np.pi)
    C=np.zeros((16,16),complex)
    for a,wa in zip(nodes,weights):
        for b,wb in zip(nodes,weights):
            hh=h0+np.pi*np.sqrt(2)*sigma*(a*z[0]+b*z[1]); L=-1j*(K(I4,hh)-K(hh.T,I4))+D
            C+=wa*wb*expm(L*t)
    C=super_u(expm(-1j*eps*(K(X,I)+K(I,X))/2))@C
    tr=I4.reshape(-1,order='F'); assert np.max(np.abs(tr@C-tr))<1e-10
    return float((np.trace(ideal.conj().T@C).real+4)/20)
ref=np.array([[.9311497834455439,.9035110483698225,.634781522140955],[.975428719107519,.9451962120409945,.6524768727377769],[.98804865476408,.9570722949621423,.6574902870961354]])
rows=[]
for i,T2 in enumerate([100,300,650]):
 for j,sigma in enumerate([0,.005,.02]):
    old=channel(T2,5000,sigma,.02,False); new=channel(T2,5000,sigma,.02,True)
    rows.append(dict(T2_us=T2,sigma_kHz=sigma*1000,original=old,archived=float(ref[i,j]),thermal_two_level=new,abs_reproduction_error=abs(old-ref[i,j])))
assert max(x['abs_reproduction_error'] for x in rows)<1e-10
# State fidelity does not identify gate fidelity: reflection fixes the input |++>.
psi=np.ones(4)/2; R=2*np.outer(psi,psi)-np.eye(4); U=np.diag([1,1,1,-1]); V=U@R
state_fidelity=abs(np.vdot(U@psi,V@psi))**2; gate_fidelity=(4+abs(np.trace(U.conj().T@V))**2)/20
out=dict(numpy=np.__version__,scipy=scipy.__version__,thermal_frequency_GHz=2.87,T_K=300,up_down_ratio=ratio,model_scope='Effective two-level reference only; thermal variant is illustrative, not full NV spin-1 bath or measured C7 kinetics',rows=rows,max_reproduction_error=max(x['abs_reproduction_error'] for x in rows),max_thermal_difference=max(abs(x['original']-x['thermal_two_level']) for x in rows),state_vs_gate_counterexample=dict(state_fidelity=state_fidelity,gate_fidelity=gate_fidelity))
print(json.dumps(out,indent=2))
