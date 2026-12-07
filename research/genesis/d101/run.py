import numpy as np,json
from pathlib import Path
rows=[]
for n in (4,6,8,12,16):
 z=1-2*((np.arange(2**n)[:,None]>>np.arange(n))&1)
 for pair in [(n//2-1,n//2),(0,n-1)]:
  j=-.5421073698/abs(pair[0]-pair[1])**3;t=.5/abs(j)
  target=j*z[:,pair[0]]*z[:,pair[1]]/4
  drift=sum(-.5421073698/(b-a)**3*z[:,a]*z[:,b]/4 for a in range(n) for b in range(a+1,n))
  f=(abs(np.exp(-2j*np.pi*t*(drift-target)).mean())**2*len(z)+1)/(len(z)+1)
  rows.append(dict(n=n,pair=pair,time_us=t,unrefocused_fidelity=float(f)))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows))
