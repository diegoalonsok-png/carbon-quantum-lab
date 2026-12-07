import numpy as np,json
from pathlib import Path
rng=np.random.default_rng(6120653); rows=[]
for hops in [18,99]:
 d=rng.normal(0,.002,(4096,hops+2)); ph=rng.normal(0,.001,(4096,hops+2))
 w=np.hypot(np.pi,d/2); a=np.prod(np.pi/w*np.sin(w*.5)*np.exp(1j*ph),axis=1)
 for Tphi in [1000,10000,100000]:
  for hold in [0,100]:
   t=(hops+2)*.5; pop=abs(a)**2*np.exp(-t/5000); coh=a*np.exp(-t/10000-t/Tphi-hold/100000); f=(3+pop+2*coh.real)/6
   rows.append(dict(hops=hops,Tphi_us=Tphi,hold_us=hold,mean=float(f.mean()),p05=float(np.quantile(f,.05))))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows))
