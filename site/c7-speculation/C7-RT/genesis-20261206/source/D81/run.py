import numpy as np,json
from pathlib import Path
from scipy.linalg import expm
base=json.loads(Path('/mnt/data/C7_D80/results.json').read_text()); rng=np.random.default_rng(6120621); N=16384
z=np.array([[1-2*((i>>k)&1) for k in range(4)] for i in range(16)]); pairs=[(0,1),(2,3),(0,2),(0,3),(1,2),(1,3)]; zz=np.array([z[:,a]*z[:,b] for a,b in pairs]); axis=np.ones(3)/np.sqrt(3); hamdist=(z[:,None,:]!=z[None,:,:]).sum(-1)
def j(v):
 r=np.linalg.norm(v,axis=-1);return 52.07*(1-3*(v@axis/r)**2)/r**3
out=[]
for b in base['results']:
 w=np.array(b['vector_nm']); s=np.array(b['translation_nm']); pos=np.array([w*0,w,s,s+w]); t=b['time_ns']/1000; nom=np.array([j(pos[k]-pos[a]) for a,k in pairs]); target=nom.copy();target[2:]=0
 draws=rng.normal(size=(N,4,3)); rows=[]
 for sigma in [.025,.05]:
  pp=pos+draws*sigma/np.sqrt(2); js=np.stack([j(pp[:,k]-pp[:,a]) for a,k in pairs],axis=1); phase=(js-target)@zz*np.pi*t/2
  for T in [100,1000,10000]:
   # independent Markov pure dephasing, Tphi in us; no T1, no pulse errors
   K=np.exp(-t/T*hamdist); u=np.exp(-1j*phase); f=(16+np.einsum('ni,ij,nj->n',u.conj(),K,u,optimize=True).real)/272
   rows.append(dict(sigma_nm=sigma,Tphi_us=T,mean=float(f.mean()),p05=float(np.quantile(f,.05)),half_difference=float(abs(f[:N//2].mean()-f[N//2:].mean()))))
 # independent single-spin Lindblad superoperator coherence check
 Z=np.diag([1.,-1.]); L=(np.kron(Z,Z)-np.eye(4))/(2*1000); err=abs(expm(L*t)[1,1]-np.exp(-t/1000))
 out.append(dict(name=b['name'],time_ns=b['time_ns'],angle_deg=b['angle_deg'],r_nm=b['r_nm'],rows=rows,scipy_coherence_error=float(err)))
res=dict(seed=6120621,samples=N,baseline='D80',model='effective ZZ plus independent Markov pure dephasing; Tphi sensitivity assumptions, not measured; no T1, leakage, MW or nuclear control',results=out);Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res))
