import numpy as np,json,itertools
from pathlib import Path
a=.3567;n=np.ones(3)/np.sqrt(3);i=np.indices((39,39,39)).reshape(3,-1).T-19;i=i[i.sum(1)%2==0];p=np.concatenate([i*a/2,i*a/2+a/4]);r=np.linalg.norm(p,axis=1);p=p[(r>=2)&(r<=3)]
def J(v):
 r=np.linalg.norm(v,axis=-1);return 52.04*(1-3*(v@n/r)**2)/r**3
p=p[np.argsort(abs(J(p)))[:120]]
x=np.arange(4)[:,None]*9*a*np.ones((1,3));rng=np.random.default_rng(6120717)
def score(d):
 v=x[None,:,:]+d[:,None,:]-x[:,None,:] # donor offsets indexed by column below
 v=x[None,:,:]+d[None,:,:]-x[:,None,:]
 j=J(v);return float(np.max(np.sqrt(np.sum(j*j,axis=1))))
base=np.tile(p[0],(4,1));best=base.copy();b=score(best);initial=b
for k in range(20000):
 d=best.copy();d[rng.integers(4)]=p[rng.integers(len(p))];s=score(d)
 if s<b:best,b=d,s
v=x[None,:,:]+best[None,:,:]-x[:,None,:];out=dict(seed=6120717,trials=20000,spacing_nm=float(np.linalg.norm(x[1])),baseline_MHz=initial,best_MHz=b,offsets_nm=best.tolist(),J_MHz=J(v).tolist(),donor_distances_nm=np.linalg.norm(best,axis=1).tolist(),scope='static secular point dipole proxy, no donor-donor interactions or dynamics')
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
