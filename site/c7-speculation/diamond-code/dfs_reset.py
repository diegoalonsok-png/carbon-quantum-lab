"""Exact conditional-coherence model of an electron-mediated nuclear DFS.
MODEL ONLY: classical Markov electron, axial hyperfine, ideal encoding/decoding.
"""
import numpy as np,json
from scipy.linalg import expm
from pathlib import Path
# Electron m_s=(0,-1,+1); symmetric transitions through 0.
Q=np.array([[-2,1,1],[1,-1,0],[1,0,-1]],float)/(3*5000)
m=np.array([0.,-1.,1.]); out=[]
# A is single-spin coupling or difference in two nuclear couplings (MHz).
# independent nuclear coherence decay doubles for the two-spin encoded coherence.
for A in (.05, .005, .0005, .00005, 0):
 for encoded in (False,True):
  if not encoded and A!=.05:continue
  L=Q-1j*2*np.pi*A*np.diag(m)-np.eye(3)*(2 if encoded else 1)/1e6
  for p in (0.,1e-4,.005):
   for k in (1,10,100):
    # Independent nuclear Z faults during each reset, not common-mode faults.
    C=(1-2*p)**(2 if encoded else 1)
    b=C*np.sum(expm(L*20*k)[:,0]);assert abs(b)<=1+1e-10
    for n in (100,1000,10000):
     c=b**(n//k);out.append(dict(delta_A_MHz=A,encoded=encoded,reset_Z_per_spin=p,interval=k,cycles=n,coherence_abs=float(abs(c)),mean_fidelity_after_known_phase_correction=float((2+abs(c))/3)))
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(status='MODEL ONLY TRL2',rows=out,limitations='No transverse hyperfine, charge state, nuclear T1, imperfect pulses, encoding overhead or measured device. Phase correction assumes known deterministic phase.'),indent=2))
print(len(out),'scenarios')
for r in out:
 if r['cycles']==10000 and r['reset_Z_per_spin']==.0001 and r['interval']==10:print(r)
