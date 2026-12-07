"""R15 optical density-block model, reduced to functions required by the R14 reset gate.
Illustrative parameters; no experimental calibration except assumed equilibrium.
"""
import numpy as np
from scipy.optimize import brentq
N=9; I=np.eye(2); X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]); E=np.eye(4)
def rates(p,rec):
 q=np.zeros((N,N))
 def j(a,b,k):q[b,a]+=k;q[a,a]-=k
 for i in range(3):
  j(i,i+3,50*p);j(i+3,i,1/.012);j(i+3,6,10 if i==0 else 65);j(i+3,7,1*p);j(6,i,3 if i==0 else 1);j(8,i,rec*p/3)
 j(7,8,30*p);j(8,7,50)
 for i in (1,2):j(0,i,1/15000);j(i,0,1/15000)
 return q
def equilibrium(p,rec):
 q=rates(p,rec);q[-1,:]=1;b=np.zeros(N);b[-1]=1;return np.linalg.solve(q,b)
rec=brentq(lambda r:equilibrium(1,r)[:7].sum()-.72,1e-8,100)
def generator(p,A,Ae,neutral,trans,Tn):
 q=rates(p,rec);L=np.kron(q,E).astype(complex)
 freqs=[0,-A,A,0,-Ae,Ae,0,neutral,neutral]
 for i,f in enumerate(freqs):
  h=np.pi*((.2141+f)*Z+(trans*abs(f) if i in (4,5,7,8) else 0)*X)
  L[4*i:4*i+4,4*i:4*i+4]+=-1j*(np.kron(I,h)-np.kron(h.T,I))+(np.kron(Z,Z)-E)/(2*Tn)
 return L
perm=np.arange(N);perm[:2]=[1,0];F=np.kron(np.eye(N)[perm],E)
P=np.kron(np.diag([1]*7+[0]*2),E)
B=np.zeros((4*N,4),complex);B[:4]=E; S=np.tile(E,(1,N))
def metrics(M,n):
 b=np.linalg.matrix_power(M,n)@B; C=S@b; tr=np.array([1,0,0,1]);success=float(np.real(tr@C@tr/2))
 if success<1e-14:return dict(success=success,Fent=None,Favg=None,coherence=None,g0_joint=None,Fent_Z_aligned=None)
 C/=success;assert np.max(abs(tr@C-tr))<1e-7
 choi=C.reshape((2,2,2,2),order='F').transpose(2,0,3,1).reshape(4,4)/2
 assert np.linalg.eigvalsh((choi+choi.conj().T)/2).min()>-1e-7
 ent=float(np.trace(C).real/4);coh=abs(C[1,1]); ent_z=float((C[0,0].real+C[3,3].real+2*coh)/4)
 return dict(success=success,Fent=ent,Favg=(2*ent+1)/3,coherence=float(coh),Fent_Z_aligned=ent_z,g0_joint=float(np.real(tr@b[:4]@tr/2)),NVminus_joint=float(np.real(tr@S@P@b@tr/2)))
