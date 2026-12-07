import numpy as np,json,itertools
from pathlib import Path
# Exact axial FCC translations and secular dipolar screening; no material energy model.
a=.3567
rows=[]
for m,e in itertools.product(range(12,22,2),[-.02,-.01,0,.01,.02]):
 r=a*m*np.sqrt(3)/2*(1+e); j=104.14/r**3
 rows.append(dict(m=m,strain=e,r_nm=r,CZ_us=.5/j,with_control_us=.5/j+.1))
result=dict(model='geometry only; 100 ns assumed control overhead',rows=rows,passing=int(sum(r['with_control_us']<=1 for r in rows)))
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2));print(result['passing'],len(rows))
