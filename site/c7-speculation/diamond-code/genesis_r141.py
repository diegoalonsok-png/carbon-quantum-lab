"""R14.1 sensitivity model, no hardware measurements or optical pulse synthesis."""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
I=np.eye(2); E=np.eye(3); Z=np.diag([1.,-1.]); X=np.array([[0.,1.],[1.,0.]])
Sz=np.diag([0.,-1.,1.]); N=6; eye=np.eye(N); e0=np.diag([1.,0.,0.]); n0=np.diag([1.,0.])
# basis (m_s=0,-1,+1) x (n=0,1), MHz and microseconds
states=[np.array(v,complex)/np.linalg.norm(v) for v in [(1,0),(0,1),(1,1),(1,-1),(1,1j),(1,-1j)]]
def superop(f):
 return np.column_stack([f(eye36[:,j].reshape((N,N),order='F')).reshape(-1,order='F') for j in range(N*N)])
eye36=np.eye(N*N,dtype=complex)
def apply(M,r):return (M@r.reshape(-1,order='F')).reshape(N,N,order='F')
def drift(A,T1,T2e,T2n,t):
 H=2*np.pi*(np.kron(Sz,A*Z/2)+np.kron(np.diag([0.,0.,56.]),I)+np.kron(np.array([[0,0,0],[0,0,.02],[0,.02,0]]),I))
 L=-1j*(np.kron(eye,H)-np.kron(H.T,eye))
 jumps=[np.kron(Sz,I)*np.sqrt(2*max(0,1/T2e-1/(2*T1))),np.kron(E,Z)*np.sqrt(1/(2*T2n))]
 for i,j in [(0,1),(1,0),(0,2),(2,0)]:
  a=np.zeros((3,3));a[i,j]=1;jumps.append(np.kron(a,I)/np.sqrt(3*T1))
 for a in jumps:
  b=a.conj().T@a;L+=np.kron(a.conj(),a)-.5*(np.kron(eye,b)+np.kron(b.T,eye))
 return expm(L*t)
def reset(r,pz,px,q):
 n=sum(r[2*j:2*j+2,2*j:2*j+2] for j in range(3))
 n=(1-pz-px)*n+pz*Z@n@Z+px*X@n@X
 return np.kron(np.diag([1-q,q/2,q/2]),n)
def rotate(i,j,a):
 u=np.eye(N);u[i,i]=u[j,j]=np.cos(a);u[i,j]=-np.sin(a);u[j,i]=np.sin(a);return u
# Coherent partial SWAP, corrected phase on transfer subspace; leakage rotation is a sensitivity parameter.
def transfer(err,leak):
 u=rotate(1,2,np.pi/2-err);u[:,2]*=-1
 return rotate(2,4,np.arcsin(np.sqrt(leak)))@u
rows=[]
for A in (.05,3.):
 for T2e in (1000,2000,5000):
  D=drift(A,5000,T2e,1000000,20.)
  for label,pz,px,q,err,leak in [('ideal_reset',0,0,0,0,0),('mild',1e-4,1e-5,.001,.02,1e-4),('stress',.005,.001,.01,.1,.005)]:
   U=transfer(err,leak);R=superop(lambda r:reset(r,pz,px,q))
   for k in (1,10,100):
    M=R@np.linalg.matrix_power(D,k)
    for n in (100,1000,10000):
     P=np.linalg.matrix_power(M,n//k);f=[];loss=[]
     for v in states:
      initial=U@np.kron(np.pad(np.outer(v,v.conj()),((0,1),(0,1))),n0)@U.conj().T
      r=apply(P,initial);assert abs(np.trace(r)-1)<1e-7 and np.linalg.eigvalsh(r).min()>-1e-7
      r=U.conj().T@r@U;el=np.einsum('aibi->ab',r.reshape(3,2,3,2));f.append(float(np.real(v.conj()@el[:2,:2]@v)));loss.append(float(el[2,2].real))
     rows.append(dict(A_MHz=A,T2e_us=T2e,T1e_us=5000,T2n_us=1000000,case=label,reset_interval=k,cycles=n,resets=n//k,mean_six_state_fidelity=float(np.mean(f)),final_electronic_leakage=float(np.mean(loss))))
# unitary transfer check and trace preservation of each reset; reference ideal no-noise transfer
u=transfer(0,0);assert np.allclose(u.conj().T@u,eye)
for v in states:
 r=u@np.kron(np.pad(np.outer(v,v.conj()),((0,1),(0,1))),n0)@u.T
 assert np.allclose(sum(r[2*j:2*j+2,2*j:2*j+2] for j in range(3)),np.outer(v,v.conj()))
out=dict(status='MODEL ONLY TRL2',parameters='All rates and couplings are illustrative; no measured C7 parameters. Endpoint transfer phenomenological, not pulse synthesis. T2n=1s assumed; no charge or optical excited states. Reset applies after each block, storage-only workload, not gate computation.',rows=rows)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
print(len(rows),'scenarios')
for r in rows:
 if r['T2e_us']==2000 and r['case']=='mild' and r['cycles'] in (1000,10000):print(r)
