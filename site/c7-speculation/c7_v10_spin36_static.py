"""Static four-spin benchmark, not a gate simulation. MHz, mT, nm."""
import numpy as np
import json
from pathlib import Path
from scipy.optimize import linear_sum_assignment
S=np.array([[[0,1,0],[1,0,1],[0,1,0]],[[0,-1j,0],[1j,0,-1j],[0,1j,0]],np.diag([2**.5,0,-2**.5])],complex)/2**.5
I=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])],complex)/2
n=np.array([1,1,1])/3**.5;m=np.array([1,-1,-1])/3**.5; B=2.5*n
k=lambda a,b:np.kron(a,b)
lin=lambda v,o:np.einsum('i,ijk->jk',v,o)
def local(a):
 h=2870*lin(a,S)@lin(a,S)+28.024*lin(B,S)
 H=k(h,np.eye(2))+k(np.eye(3),.004316*lin(B,I))
 A=3.65*np.eye(3)+(3.03-3.65)*np.outer(a,a)
 for i in range(3):
  for j in range(3): H+=A[i,j]*k(S[i],I[j])
 e,v=np.linalg.eigh(H)
 return H,e,v
h1,e1,v1=local(n);h2,e2,v2=local(m)
R=k(v1,v2); H0=k(h1,np.eye(6))+k(np.eye(6),h2)
O=[k(s,np.eye(2)) for s in S]
res=[]
for u in ([1,1,1],[1,0,0],[1,1,0]):
 a=np.array(u)/np.linalg.norm(u);T=52.07/7.5**3*(np.eye(3)-3*np.outer(a,a));H=H0.copy()
 for i in range(3):
  for j in range(3): H+=T[i,j]*k(O[i],O[j])
 E,V=np.linalg.eigh(H); overlap=abs(R.conj().T@V)**2; rows,cols=linear_sum_assignment(-overlap); E=E[cols].reshape(6,6)
 J=[]
 for c in range(2):
  for d in range(2):
   j=E[2+c,2+d]-E[2+c,d]-E[c,2+d]+E[c,d]; J.append(float(j*1000))
 res.append(dict(u=u,J_conditional_kHz=J,min_overlap=float(overlap[rows,cols].min()),hermiticity_error=float(np.max(abs(H-H.conj().T)))))
print(json.dumps(res,indent=2));Path(__file__).with_name('c7_v10_static_results.json').write_text(json.dumps(dict(status='static model only; no gates, no DRAG, no Lindblad',dimension=36,results=res),indent=2))
