import numpy as np,json
from pathlib import Path
from scipy.linalg import expm
g=2*np.pi*.5;t=np.pi/(2*g);rows=[]
for d in [0,.001,.01,.05,.1]:
 for phi in [0,.01,.05,.1,.2]:
  H=np.array([[d/2,g*np.exp(-1j*phi)],[g*np.exp(1j*phi),-d/2]])
  U=expm(-1j*H*t); a=1j*U[1,0]
  rows.append(dict(detuning_rad_us=d,phase_rad=phi,transfer=float(abs(a)**2),fidelity=float((3+abs(a)**2+2*a.real)/6),corrected=float((3+abs(a)**2+2*abs(a))/6)))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2))
