import numpy as np,json
from scipy.linalg import expm
from pathlib import Path
X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]); I=np.eye(2)
A=np.kron(Z,I); B=np.kron(I,Z); C=A@B; D=np.kron(X,I)+np.kron(I,X)
rng=np.random.default_rng(6120640); offsets=rng.normal(0,.002,(128,2)); J=-.5421073698; t=1/(2*abs(J)); target=expm(-2j*np.pi*J*C*t/4)
rows=[]
for R in [5,10,20,40,80]:
 for echo in [False,True]:
  fs=[]
  for a,b in offsets:
   H=J*C/4+(a*A+b*B)/2
   if echo:
    P=expm(-2j*np.pi*(H+R*D/2)/(2*R)); F=expm(-2j*np.pi*H*t/2); U=P@F@P@F
   else: U=expm(-2j*np.pi*H*t)
   fs.append((abs(np.trace(target.conj().T@U))**2+4)/20)
  rows.append(dict(R=R,echo=echo,time_us=t+(1/R if echo else 0),mean=float(np.mean(fs)),p05=float(np.quantile(fs,.05))))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows))
