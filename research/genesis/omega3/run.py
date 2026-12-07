import numpy as np,json,itertools
from pathlib import Path
# illustrative room-temperature bulk elastic constants, GPa
C11,C12,C44=1079.,125.,578.
n=np.ones(3)/np.sqrt(3); P=np.outer(n,n); a=.3567
rows=[]
for h,s,m in itertools.product(np.linspace(-.02,.02,9),np.linspace(-.02,.02,9),range(12,22,2)):
 E=h*np.eye(3)+s*(P-np.eye(3)/3)
 d=np.diag(E); W=.5*C11*np.sum(d*d)+C12*(d[0]*d[1]+d[0]*d[2]+d[1]*d[2])+2*C44*sum(E[i,j]**2 for i,j in [(0,1),(0,2),(1,2)])
 r=a*m*np.sqrt(3)/2*(1+h+2*s/3); t=.5*r**3/104.14+.1
 rows.append(dict(h=float(h),s=float(s),m=m,energy_meV_atom=float(W*1e9*(a*1e-9)**3/8/1.602176634e-22),CZ_control_us=float(t)))
assert min(x['energy_meV_atom'] for x in rows)>=0
out=dict(model='linear cubic elasticity, axial secular ZZ, assumed 100 ns overhead',rows=rows,passing=sum(x['CZ_control_us']<=1 for x in rows),born_margins_GPa=[C11-C12,C11+2*C12,C44])
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(len(rows),out['passing'],out['born_margins_GPa']);print(max(x['energy_meV_atom'] for x in rows));print([x for x in rows if x['h']==0 and x['m']==18 and x['s'] in [0,.02,-.02]])
