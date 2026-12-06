"""Convergence and complete-positivity audit of the historical effective ZZ channel.
Not a driven spin-1 or experimental C7 validation. Frequency MHz, time us.
"""
import json
import numpy as np
import scipy
from scipy.linalg import expm
from numpy.polynomial.hermite import hermgauss
I=np.eye(2); X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]); A=np.array([[0,1],[0,0]],complex); K=np.kron; I4=np.eye(4); J=.055; t=1/(2*J)
def super_u(u): return K(u.conj(),u)
def dissipator(a):
    b=a.conj().T@a
    return K(a.conj(),a)-.5*(K(I4,b)+K(b.T,I4))
def channel(T2,T1,sigma,eps,order):
    z=[K(Z,I),K(I,Z)]; aa=[K(A,I),K(I,A)]
    h0=2*np.pi*J*K(Z,Z)/4; ideal=super_u(expm(-1j*h0*t)); gphi=1/T2-1/(2*T1)
    D=sum(gphi/2*dissipator(v) for v in z)+sum(dissipator(v)/T1 for v in aa)
    nodes,weights=hermgauss(order); weights/=np.sqrt(np.pi)
    C=np.zeros((16,16),complex)
    for a,wa in zip(nodes,weights):
        for b,wb in zip(nodes,weights):
            hh=h0+np.pi*np.sqrt(2)*sigma*(a*z[0]+b*z[1]); L=-1j*(K(I4,hh)-K(hh.T,I4))+D
            C+=wa*wb*expm(L*t)
    C=super_u(expm(-1j*eps*(K(X,I)+K(I,X))/2))@C
    choi=np.zeros((16,16),complex)
    for i in range(4):
        for j in range(4):
            choi[4*i:4*i+4,4*j:4*j+4]=C[:,i+4*j].reshape((4,4),order='F')
    tr=I4.reshape(-1,order='F')
    return dict(fidelity=float((np.trace(ideal.conj().T@C).real+4)/20), trace_error=float(np.max(np.abs(tr@C-tr))),choi_hermiticity_error=float(np.max(np.abs(choi-choi.conj().T))),choi_min_eigenvalue=float(np.linalg.eigvalsh((choi+choi.conj().T)/2)[0]))
rows=[]
for T2 in [100,300,650]:
    for sigma in [0,.005,.02]:
        a={str(n):channel(T2,5000,sigma,.02,n) for n in (7,15,25)}
        rows.append(dict(T2_us=T2,sigma_kHz=sigma*1000,orders=a,delta7_25=abs(a['7']['fidelity']-a['25']['fidelity']),delta15_25=abs(a['15']['fidelity']-a['25']['fidelity'])))
checks=[q for r in rows for q in r['orders'].values()]
assert min(q['choi_min_eigenvalue'] for q in checks)>-1e-10
assert max(q['trace_error'] for q in checks)<1e-10
assert max(q['choi_hermiticity_error'] for q in checks)<1e-10
out=dict(numpy=np.__version__,scipy=scipy.__version__,scope='Historical effective two-level one-way relaxation model only; same Liouvillian, higher Gauss-Hermite orders, Choi check',rows=rows,max_delta7_25=max(r['delta7_25'] for r in rows),max_delta15_25=max(r['delta15_25'] for r in rows),min_choi_eigenvalue=min(q['choi_min_eigenvalue'] for q in checks),max_trace_error=max(q['trace_error'] for q in checks),max_choi_hermiticity_error=max(q['choi_hermiticity_error'] for q in checks))
print(json.dumps(out,indent=2))
