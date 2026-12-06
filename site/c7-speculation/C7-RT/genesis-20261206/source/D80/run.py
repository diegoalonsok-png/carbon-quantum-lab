import numpy as np, json
from pathlib import Path
from scipy.constants import mu_0, h, physical_constants
from scipy.linalg import expm
A=.3567; axis=np.ones(3)/np.sqrt(3); C=52.07; seed=6120620
# FCC translations of the same diamond sublattice, same NV orientation.
def j(v):
 r=np.linalg.norm(v,axis=-1); c=(v@axis)/r
 return C*(1-3*c*c)/r**3
n=np.indices((71,71,71)).reshape(3,-1).T-35
v=n[(n.sum(axis=1)%2==0)]*A/2
r=np.linalg.norm(v,axis=1); v=v[(r>=2)&(r<=6.1)]; r=np.linalg.norm(v,axis=1)
q=np.abs(j(v)); ang=np.degrees(np.arccos(np.clip(np.abs(v@axis)/r,0,1)))
# Analytic relative gradient norm, used only for ranking; exact Monte Carlo below.
grad=np.stack([(j(v+np.eye(3)[k]*1e-5)-j(v-np.eye(3)[k]*1e-5))/2e-5 for k in range(3)],axis=1)
score=np.linalg.norm(grad,axis=1)/q
z=np.array([[1-2*((i>>k)&1) for k in range(4)] for i in range(16)])
zz=np.array([z[:,i]*z[:,k] for i,k in [(0,1),(2,3),(0,2),(0,3),(1,2),(1,3)]])
rng=np.random.default_rng(seed); draws=rng.normal(size=(16384,4,3)); out=[]
# rank within angular bands; then search pair translation for low cross coupling
for name,lo,hi in [('axial',0,10),('oblique',20,45),('lateral',80,90.0001)]:
 ids=np.flatnonzero((ang>=lo)&(ang<hi)&(q>=.5)); i=ids[np.argmin(score[ids])]; w=v[i]; t=.5/q[i]
 # translation scan FCC within 15–25 nm, sample 100k candidates, exact lattice
 m=rng.integers(-141,142,size=(180000,3)); m=m[m.sum(axis=1)%2==0]*A/2
 d=np.linalg.norm(m,axis=1); m=m[(d>=15)&(d<=25)]
 cross=np.stack([j(m),j(m+w),j(m-w),j(m)],axis=1)
 k=np.argmin(np.linalg.norm(cross,axis=1)); shift=m[k]; pos=np.array([np.zeros(3),w,shift,shift+w]); nominal=np.array([j(pos[b]-pos[a]) for a,b in [(0,1),(2,3),(0,2),(0,3),(1,2),(1,3)]])
 target=nominal.copy(); target[2:]=0
 rows=[]
 for sigma in [0,.025,.05,.075,.1]:
  pp=pos+draws*sigma/np.sqrt(2) # relative Cartesian sigma, not each centre
  js=np.stack([j(pp[:,b]-pp[:,a]) for a,b in [(0,1),(2,3),(0,2),(0,3),(1,2),(1,3)]],axis=1)
  phase=(js-target)@zz*(np.pi*t/2); f=(16+np.abs(np.exp(-1j*phase).sum(axis=1))**2)/272
  rows.append(dict(relative_sigma_nm=sigma,mean=float(f.mean()),p05=float(np.quantile(f,.05))))
 # independent scipy matrix exponential check for nominal diagonal channel
 H=np.diag((nominal-target)@zz*(np.pi*t/2)); fs=(16+abs(np.trace(expm(-1j*H)))**2)/272
 out.append(dict(name=name,eligible=len(ids),vector_nm=w.tolist(),angle_deg=float(ang[i]),r_nm=float(r[i]),J_MHz=float(j(w)),time_ns=float(t*1000),translation_nm=shift.tolist(),cross_kHz=(nominal[2:]*1000).tolist(),rows=rows,scipy_nominal_error=float(abs(fs-rows[0]['mean']))))
res=dict(seed=seed,grid_candidates=len(v),samples=16384,model='effective ZZ H/h=sum J ZZ/4; ideal fixed local phases, no control/leakage/noise except geometry, simultaneous two CZ',results=out)
Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2)); print(json.dumps(res,indent=2))
