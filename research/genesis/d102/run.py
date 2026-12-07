import json, math
from pathlib import Path
rows=[]
for n in [4,8,16,32,64,100]:
 for cycles in [100,1000,10000]:
  for p in [1e-4,1e-3]:
   for q in [0,1e-5]:
    for protected in [False,True]:
     e=3*p*p-2*p**3 if protected else p
     a=(1-2*e)**cycles
     s=((1+a)/2)**n
     success=s*(1-q)**cycles*(1-1e-4)**n
     rows.append(dict(n=n,cycles=cycles,p=p,q=q,protected=protected,success=success))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2))
print(len(rows))
