"""Cross-backend check of the static two-spin reference, no device claim."""
import json, torch
import numpy as np
from scipy.linalg import expm
T=torch.complex128
x=torch.tensor([[0,1,0],[1,0,1],[0,1,0]],dtype=T)/2**.5
y=torch.tensor([[0,-1j,0],[1j,0,-1j],[0,1j,0]],dtype=T)/2**.5
z=torch.diag(torch.tensor([1,0,-1],dtype=T)); s=(x,y,z); eye=torch.eye(3,dtype=T)
H0=torch.kron(2870*(z@z)+28.02495*3*z,eye)+torch.kron(eye,2870*(z@z)+28.02495*3*z)
t=2.0255185327443828; rows=[]
for label,v in [('parallel',[0,0,1]),('magic',[(2/3)**.5,0,1/3**.5]),('perpendicular',[1,0,0])]:
    u=torch.tensor(v,dtype=torch.float64); A=52.07/7.5**3*(torch.eye(3,dtype=torch.float64)-3*torch.outer(u,u))
    H=H0+sum(A[i,j]*torch.kron(s[i],s[j]) for i in range(3) for j in range(3))
    # Remove a common energy to reduce global phase error, no change to observables.
    H=H-torch.trace(H)/9*torch.eye(9,dtype=T)
    # Hermitian eigensolver in Torch, independent of SciPy expm algorithm.
    e,w=torch.linalg.eigh(H); Ut=(w*torch.exp(-2j*torch.pi*t*e))@w.mH
    Us=expm(-2j*np.pi*t*H.numpy()); err=float(np.max(np.abs(Ut.numpy()-Us)))
    assert err<1e-9
    rows.append(dict(geometry=label,max_unitary_element_difference=err))
print(json.dumps(dict(scope='Cross-backend coherent static unitary only; identical physical assumptions',torch=torch.__version__,rows=rows,max_error=max(x['max_unitary_element_difference'] for x in rows)),indent=2))
