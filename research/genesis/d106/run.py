import numpy as np,json
from pathlib import Path
rng=np.random.default_rng(6120646)
rows=[]
# Gaussian quasi-static longitudinal noise; pair encoding |01>,|10>.
for rho in [0,.5,.9,.99,.999]:
 for mismatch in [0,.01,.05]:
  a,b=rng.normal(size=(2,65536)); x=.002*a; y=.002*(1+mismatch)*(rho*a+np.sqrt(1-rho*rho)*b)
  for t in [100,1000]:
   v=(.002**2)*(1+(1+mismatch)**2-2*rho*(1+mismatch)); c=np.exp(-.5*(2*np.pi*t)**2*v); mc=np.cos(2*np.pi*t*(x-y)).mean(); base=np.exp(-.5*(2*np.pi*t*.002)**2)
   rows.append(dict(rho=rho,mismatch=mismatch,t_us=t,coherence=float(c),mc=float(mc),baseline=float(base),register_success={str(n):float(((1+c)/2)**(n//2)) for n in [4,8,16,64,100]}))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2))
for r in rows:
 if r['mismatch']==0 and r['t_us']==100: print(r)
