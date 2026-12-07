import numpy as np,json
from pathlib import Path
# Effective end-to-end single excitation channel, vacuum reference.
# Explicit sequential exchange, independent amplitude damping and phase noise.
rng=np.random.default_rng(6120652); rows=[]
for n in [4,8,16,32,64,100]:
 d=rng.normal(0,.02,(4096,n+1)); ph=rng.normal(0,.01,(4096,n+1))
 for scale in [1,.1]:
  for hold in [0,100,1000]:
   g=np.pi; w=np.hypot(g,d*scale/2); a=np.prod(g/w*np.sin(w*.5)*np.exp(1j*ph*scale),axis=1)
   # n-1 electronic hops plus two hypothetical nuclear swaps
   duration=(n+1)*.5; T1=5000; Tphi=1000; nuclearTphi=100000
   pop=abs(a)**2*np.exp(-duration/T1); coh=a*np.exp(-duration/(2*T1)-duration/Tphi-hold/nuclearTphi)
   f=(3+pop+2*coh.real)/6
   rows.append(dict(n=n,scale=scale,hold_us=hold,mean=float(f.mean()),p05=float(np.quantile(f,.05)),readout_proxy=float(f.mean()*.999**2)))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2));print([r for r in rows if r['scale']==.1 and r['hold_us']==100])
