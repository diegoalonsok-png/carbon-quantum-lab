import numpy as np,json
from pathlib import Path
a=.3567;n=np.ones(3)/np.sqrt(3)
i=np.indices((39,39,39)).reshape(3,-1).T-19;i=i[i.sum(1)%2==0];p=np.concatenate([i*a/2,i*a/2+a/4]);r=np.linalg.norm(p,axis=1);mask=(r>=2)&(r<=3);p=p[mask];r=r[mask];c=p@n/r;j=52.04*(1-3*c*c)/r**3;k=1e9*np.exp(-9*(r-2));ready=1/(1+100/k+.01)
bound=np.abs(j)+52.04*12*.025/(r-.025)**4
idx=np.argsort(bound);rows=[dict(position_nm=p[t].tolist(),r_nm=float(r[t]),angle_deg=float(np.degrees(np.arccos(c[t]))),J_MHz=float(j[t]),bound_MHz=float(bound[t]),ready=float(ready[t])) for t in idx[:20]]
out=dict(count=len(r),exact_magic=int(np.sum(abs(j)<1e-10)),best=rows,assumptions='point dipole secular only; illustrative tunneling; 25 pm bounded displacement; no spin dynamics')
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
