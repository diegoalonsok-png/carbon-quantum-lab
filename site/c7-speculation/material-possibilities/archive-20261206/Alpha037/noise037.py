"""MODEL ONLY: ideal logical control, static Gaussian electronic detuning plus independent Markov dephasing. No finite MW, relaxation or leakage."""
import numpy as np, json
from pathlib import Path
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex); I=np.eye(2); Z=np.diag([1,-1]); P0=np.diag([1,0]); P1=np.diag([0,1]); V=np.kron(P0,I)+np.kron(P1,-1j*X)
# Two halves on same logical branch in toggling frame, requiring RF selectivity switched in physical frame and two ideal MW X pulses.
A=np.kron(P1,X); E=np.kron(Z,I); M=np.kron(X,I)
R=expm(-1j*np.pi*A/4); R0=M@R@M
assert np.max(abs(M@R0@M@R-V))<1e-12
# Gaussian quadrature for detuning; electronic noise commutes with conditional RF in this idealization.
x,w=np.polynomial.hermite.hermgauss(96); rows=[]
for name,T,tstar,tphi in [('NV',20.560896,2.,390.),('PL6',1.183678,0.46,4.62)]:
 for ts in [tstar,10.,100.]:
  sigma=1/(np.sqrt(2)*np.pi*ts)
  for echo in [False,True]:
   # exact average of trace overlap, with Markov electronic Z error independently applied
   p=(1-np.exp(-T/tphi))/2; vals=[]
   for d in np.sqrt(2)*sigma*x:
    D=expm(-1j*np.pi*d*T*E/2)
    U=M@R0@D@M@R@D if echo else R@D@R@D
    # spectator doubles trace and logical dimension to 8
    vals.append((1-p)*abs(2*np.trace(V.conj().T@U))**2+p*abs(2*np.trace(V.conj().T@E@U))**2)
   f=(np.dot(w,vals)/np.sqrt(np.pi)+8)/72
   c=np.exp(-T/tphi)*(1 if echo else np.exp(-(T/ts)**2))
   exact=(5+4*c)/9
   assert abs(f-exact)<1e-6, (f,exact)
   rows.append(dict(material=name,T_us=T,Tstar_us=ts,Tphi_us=tphi,echo=echo,Favg=float(exact),quadrature=float(f)))
Path(__file__).with_name('noise037.json').write_text(json.dumps(rows,indent=2)); print(json.dumps(rows,indent=2))