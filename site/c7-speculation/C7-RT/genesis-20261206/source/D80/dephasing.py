import numpy as np,json
from pathlib import Path
p=Path(__file__).parent; a=json.loads((p/'results.json').read_text()); axis=np.ones(3)/np.sqrt(3)
def j(v):
 r=np.linalg.norm(v,axis=-1); return 52.07*(1-3*((v@axis)/r)**2)/r**3
pairs=[(0,1),(2,3),(0,2),(0,3),(1,2),(1,3)]; z=np.array([[1-2*((i>>k)&1) for k in range(4)] for i in range(16)]); zz=np.array([z[:,i]*z[:,k] for i,k in pairs]); dist=(z[:,None,:]!=z[None,:,:]).sum(axis=2); draws=np.random.default_rng(a['seed']).normal(size=(16384,4,3)); out=[]
for g in a['results']:
 w=np.array(g['vector_nm']); s=np.array(g['translation_nm']); pos=np.array([np.zeros(3),w,s,s+w]); t=g['time_ns']/1000; target=np.array([j(w),j(w),0,0,0,0]);
 for sigma in [.025,.05]:
  pp=pos+draws*sigma/np.sqrt(2); js=np.stack([j(pp[:,b]-pp[:,a]) for a,b in pairs],axis=1); u=np.exp(-1j*(js-target)@zz*(np.pi*t/2));
  for T2 in [100,600,1800]:
   kernel=np.exp(-dist*t/T2); fe=np.einsum('bi,ij,bj->b',u.conj(),kernel,u,optimize=True).real/256; f=(16*fe+1)/17
   out.append(dict(geometry=g['name'],sigma_nm=sigma,T2_us=T2,mean=float(f.mean()),p05=float(np.quantile(f,.05))))
(p/'dephasing.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
