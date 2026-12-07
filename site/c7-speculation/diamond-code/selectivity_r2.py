import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]])
Z=np.diag([1,-1])
for d in [3,4,5,6,10,20]:
    J=104.08/d**3
    t=.5/J
    for det in [3.03,20,65,200]:
        omega=2.5
        tp=.5/omega
        U=expm(-1j*np.pi*tp*(omega*X+det*Z))
        print(d,det,round(t+2*tp,6),round(abs(U[1,0])**2,8))
