import numpy as np,json
from scipy.linalg import eigh,expm
from pathlib import Path
S=[np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2),np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/np.sqrt(2),np.diag([1,0,-1])]; s=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([1,-1])/2]
rows=[]
for r in [2,2.5,2.9454760331523664,3]:
 for angle in [0,54.735610317245346,125.22724620559599,90]:
  u=np.array([np.sin(np.deg2rad(angle)),0,np.cos(np.deg2rad(angle))]); T=52.04/r**3*(np.eye(3)-3*np.outer(u,u)); V=sum(T[i,j]*np.kron(S[i],s[j]) for i in range(3) for j in range(3))
  for B in [.005,.02,.05]:
   H=np.kron(2870*S[2]@S[2]+28000*B*S[2],np.eye(2))+np.kron(np.eye(3),28000*B*s[2])+V
   e,Q=eigh(H); ts=np.linspace(0,1,1001); U=np.einsum('ij,tj,kj->tik',Q,np.exp(-2j*np.pi*ts[:,None]*e),Q.conj()); P=np.abs(U)**2
   rows.append(dict(r=r,angle=angle,B=B,zz=T[2,2],tensor_norm=np.linalg.norm(T),max_population_departure=float(np.max(1-np.diagonal(P,axis1=1,axis2=2))),max_nv_plus_leak=float(np.max(P[:,:2,2:4].sum(axis=1)))))
out=dict(rows=rows,limitations='neutral donor electron only; no hyperfine, charge switching, pulses or bath; population departure is not gate infidelity');Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2))
