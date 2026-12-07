import numpy as np,json
from scipy.linalg import eigh,expm
from pathlib import Path
S=[np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2),np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/np.sqrt(2),np.diag([1,0,-1])]; s=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([1,-1])/2]
rows=[];err=0
for r in [2,2.5,2.9454760331523664,3]:
 for angle in [54.735610317245346,125.22724620559599]:
  u=np.array([np.sin(np.deg2rad(angle)),0,np.cos(np.deg2rad(angle))]);T=52.04/r**3*(np.eye(3)-3*np.outer(u,u));V=sum(T[i,j]*np.kron(S[i],s[j]) for i in range(3) for j in range(3))
  for B in np.arange(5,51)*.001:
   H0=np.kron(2870*S[2]@S[2]+28000*B*S[2],np.eye(2))+np.kron(np.eye(3),28000*B*s[2]);H=H0+V;e,Q=eigh(H);t=1.;U=(Q*np.exp(-2j*np.pi*t*e))@Q.conj().T;W=np.diag(np.exp(2j*np.pi*t*np.diag(H0)))@U
   A=W[2:6,2:6].reshape(2,2,2,2);K=[A[:,i,:,j]/np.sqrt(2) for i in range(2) for j in range(2)];F=(sum(abs(np.trace(k))**2+np.trace(k.conj().T@k).real for k in K))/6
   rows.append(dict(r=r,angle=angle,B_mT=round(B*1000),F=float(F)))
   if B==.02:err=max(err,float(np.max(abs(U-expm(-2j*np.pi*H)))))
out=dict(rows=rows,expm_max_error=err,limitations='1 us idle identity fidelity including leakage, maximally mixed neutral donor, no pulses or bath')
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(len(rows),err);print(max(rows,key=lambda x:x['F']));print(max((x for x in rows if x['r']==2.9454760331523664 and x['angle']>90),key=lambda x:x['F']))
