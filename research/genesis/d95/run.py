import numpy as np,json
from pathlib import Path
rng=np.random.default_rng(6120635)
rows=[]
for n in [4,8,16,32,64,100]:
 for p in [.0001,.001,.01]:
  for q in [0,.0001,.001]:
   logical=3*p*p-2*p**3
   effective=logical+q-2*logical*q
   m=3*n-1
   raw=(1+(1-2*p)**m)/2
   protected=(1+(1-2*effective)**m)/2
   errors=rng.binomial(m,effective,20000)
   mc=float(np.mean(errors%2==0))
   rows.append(dict(n=n,p=p,q=q,raw=raw,protected=protected,mc=mc))
Path(__file__).with_name('results.json').write_text(json.dumps(dict(seed=6120635,rows=rows),indent=2))
for r in rows:
 if r['p']==.001 and r['q']==.0001: print(r)
