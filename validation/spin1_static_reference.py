"""Independent spin-1 static reference, not a calibrated C7 gate. MHz, nm, us."""
import json, numpy as np, scipy
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.constants import h,k,mu_0,physical_constants
X=np.array([[0,1,0],[1,0,1],[0,1,0]],complex)/np.sqrt(2)
Y=np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]],complex)/np.sqrt(2)
Z=np.diag([1.,0.,-1.]); S=[X,Y,Z]; I=np.eye(3); D=2870.; gamma=28.02495; B=3.; D0=52.07
ix=[4,5,7,8]; d=4; rows=[]
for label,u in [('parallel',[0,0,1]),('magic',[np.sqrt(2/3),0,1/np.sqrt(3)]),('perpendicular',[1,0,0])]:
    u=np.array(u); A=D0/7.5**3*(np.eye(3)-3*np.outer(u,u)); J=A[2,2]
    Hdd=sum(A[i,j]*np.kron(S[i],S[j]) for i in range(3) for j in range(3))
    H0=np.kron(D*Z@Z+gamma*B*Z,I)+np.kron(I,D*Z@Z+gamma*B*Z)
    H=H0+Hdd; t=2.0255185327443828
    U=expm(-2j*np.pi*H*t); V=U[np.ix_(ix,ix)]
    survival=float(np.trace(V.conj().T@V).real/d)
    # Remove free local evolution only; compare to diagonal longitudinal target.
    target=np.diag(np.exp(-2j*np.pi*(np.diag(H0)[ix]+np.diag(Hdd)[ix])*t))
    unconditional=float((np.trace(V.conj().T@V).real+abs(np.trace(target.conj().T@V))**2)/(d*(d+1)))
    assert np.max(abs(U.conj().T@U-np.eye(9)))<1e-9
    rows.append(dict(geometry=label,J_MHz=float(J),full_tensor_norm_MHz=float(np.linalg.norm(A)),logical_exchange_MHz=float(abs(Hdd[5,7])),survival=survival,unconditional_fidelity_to_longitudinal_target=unconditional))
thresholds={}
for n in (2,4):
    dim=2**n
    def f(T): return (dim*((1+np.exp(-1/T))/2)**n+1)/(dim+1)
    thresholds[str(n)]=brentq(lambda T:f(T)-.999,1,1e6)
muB=physical_constants['Bohr magneton'][0]; pref=mu_0*(2.0023*muB)**2/(4*np.pi*h)*1e21
out=dict(scope='Static two-spin reference at 3 mT, same axes, 7.5 nm, 2.0255 us; no pulses, nuclei or noise. Fidelity includes leakage and compares to longitudinal target, not necessarily CZ.',numpy=np.__version__,scipy=scipy.__version__,dipolar_prefactor_MHz_nm3=pref,thermal_ratio_300K=float(np.exp(-h*2.87e9/(k*300))),dephasing_Tphi_us_for_Favg_0p999_at_1us=thresholds,rows=rows)
print(json.dumps(out,indent=2))
