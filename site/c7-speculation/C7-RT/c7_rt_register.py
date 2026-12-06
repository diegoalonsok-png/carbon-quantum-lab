"""C7-RT 12-level NV + 15N + 13C baseline. MODEL ONLY, TRL 2."""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh
D=2870.0; ge=28.024; gn=-0.004316; gc=0.010705
S=[np.array([[0,1,0],[1,0,1],[0,1,0]],complex)/np.sqrt(2),
np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]],complex)/np.sqrt(2),
np.diag([1,0,-1]).astype(complex)]
I=[np.array([[0,1],[1,0]],complex)/2,np.array([[0,-1j],[1j,0]],complex)/2,np.diag([1,-1]).astype(complex)/2]
def emb(op,k,dims=(3,2,2)):
 a=[np.eye(d,dtype=complex) for d in dims];a[k]=op
 return np.kron(np.kron(a[0],a[1]),a[2])
E=[emb(x,0) for x in S];N=[emb(x,1) for x in I];C=[emb(x,2) for x in I]
def hamiltonian(B=2.0,A15=(0,0,3.03),A13=(.15,.15,.35)):
 H=D*E[2]@E[2]+ge*B*E[2]-gn*B*N[2]-gc*B*C[2]
 for k in range(3): H+=A15[k]*E[k]@N[k]+A13[k]*E[k]@C[k]
 return (H+H.conj().T)/2
def run():
 H=hamiltonian();w,v=eigh(H);drive=E[0];tr=[]
 for i in range(12):
  for j in range(i+1,12):
   s=float(abs(np.vdot(v[:,i],drive@v[:,j]))**2)
   if s>1e-8:tr.append(dict(i=i,j=j,frequency_MHz=float(w[j]-w[i]),strength=s))
 tr.sort(key=lambda x:x["strength"],reverse=True)
 out=dict(status="MODEL ONLY; TRL 2; no fabricated/ measured C7-RT device",temperature_K=300,dimension=12,B_mT=2.0,hyperfine_MHz={"15N":[0,0,3.03],"13C":[.15,.15,.35],"note":"illustrative, not measured"},checks={"hermiticity":float(np.linalg.norm(H-H.conj().T)),"eigen_residual":float(np.linalg.norm(H@v-v@np.diag(w)))},eigenvalues_MHz=w.tolist(),strongest_transitions=tr[:16],limitations=["No gates or Lindblad dynamics","No measured T1/T2 or optical readout","No strain, charge noise or full nuclear bath","Not a fabrication-yield prediction"])
 Path(__file__).with_name("c7_rt_register_results.json").write_text(json.dumps(out,indent=2)+"\n")
 print(json.dumps(out,indent=2))
 assert out["checks"]["hermiticity"]<1e-12 and out["checks"]["eigen_residual"]<1e-8
if __name__=="__main__":run()
