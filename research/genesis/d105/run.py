import math,json
from pathlib import Path
rows=[]
for n in [4,8,16,32,64,100]:
 for cycles in [100,1000,10000]:
  for p in [1e-3,1e-4,1e-5]:
   for protected in [False,True]:
    # Effective independent phase parity; ideal repetition recovery plus residual syndrome fault.
    e=3*p*p-2*p**3 if protected else p
    q=1e-6 if protected else 0
    e=e+q-2*e*q
    # One effective write/read phase fault each, plus repeated processing cycles.
    c=(1-2*e)**cycles*(1-2*p)**2
    # Conservative initialization/readout survival; not general circuit fidelity.
    s=((1+c)/2)**n*(1-1e-4)**(2*n)
    rows.append(dict(n=n,cycles=cycles,p=p,protected=protected,success=s))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2))
print(len(rows))
for r in rows:
 if r['cycles']==10000 and r['p']==1e-5: print(r)
