"""D9.2b: simultaneous two-tone pair echo, with Rabi cap per tone."""
from pathlib import Path
import hashlib
p=Path(__file__).resolve().parent.parent/'D92a'/'run.py'
if not p.exists(): p=Path(__file__).resolve().parent.parent/'genesis_D92a'/'run.py'
exec(p.read_text().split('out=[];n=64;')[0])
idx3=[tuple(np.flatnonzero(m[:,i]==s) for s in [1,0,-1]) for i in range(4)]
def run(j,d,c,g,T,f,pat,shape,steps):
 h=j@zz+d@m.T+c@(m*m).T; a=np.broadcast_to(base,(len(j),81,16)).copy(); free=np.exp(-2j*np.pi*h*f/4)[...,None]; half=np.exp(-1j*np.pi*h*T/steps)[...,None]
 for sites,sign in zip([(2,3),(0,1),(2,3),(0,1)],pat):
  a*=free
  for k in range(steps):
   a*=half; w=1 if shape=='square' else 2*np.sin(np.pi*(k+.5)/steps)**2
   for i in sites:
    x,y,z=idx3[i]; u=g[:,i,0,None,None]; v=sign*g[:,i,1,None,None]; n=np.sqrt(u*u+v*v); u=u/n; v=v/n; th=np.pi*w*n/(np.sqrt(2)*steps); co=np.cos(th); si=-1j*np.sin(th); aa=a[:,x,:].copy(); bb=a[:,y,:].copy(); cc=a[:,z,:].copy(); bright=u*aa+v*cc; change=(co-1)*bright+si*bb; a[:,x,:]=aa+u*change; a[:,z,:]=cc+v*change; a[:,y,:]=co*bb+si*bright
   a*=half
 return a[:,q,:]
def nom(T,f,pat,shape,steps):
 a=run(J[None],np.zeros((1,4)),np.zeros((1,4)),np.ones((1,4,2)),T,f,pat,shape,steps); ph=phases(a[0]); return metric(a,ph)[0][0],ph
n=64; delta=rng.normal(0,.025/np.sqrt(2),(n,4,3)); js=couplings(pos+delta); d=rng.normal(size=(n,4)); c=rng.normal(size=(n,4)); g0=rng.normal(size=(n,1,1)); gt=rng.normal(size=(n,1,2))
rows=[]; count=0
for shape in ['square','sine2']:
 for label,pat in [('same',[1,1,1,1]),('alternating',[1,1,-1,-1])]:
  cand=[]
  for peak in [15,20,25]:
   T=(1 if shape=='square' else 2)/(np.sqrt(2)*peak); hi=min(.55,1-4*T)
   for f in np.linspace(0,hi,15):
    F,_=nom(T,f,pat,shape,8); cand.append((F,T,f,peak)); count+=1
  _,T,f,peak=max(cand); hi=min(.55,1-4*T); opt=minimize_scalar(lambda x:-nom(T,x,pat,shape,24)[0],bounds=(max(0,f-.04),min(hi,f+.04)),method='bounded',options={'xatol':1e-8}); f=float(opt.x); F,ph=nom(T,f,pat,shape,64); F32,_=nom(T,f,pat,shape,32)
  row=dict(shape=shape,phase_pattern=label,peak_Rabi_per_tone_MHz=peak,inversion_ns=T*1000,free_ns=f*1000,total_ns=(f+4*T)*1000,nominal_F=float(F),nominal_step_difference=float(abs(F-F32)),cases=[])
  for sd,gain in [(0,0),(.005,.001),(.05,.005)]:
   g=np.broadcast_to(1+gain*g0+gain/2*gt,(n,4,2)); a=run(js,sd*d,sd*c,g,T,f,pat,shape,48); ff,s=metric(a,ph); row['cases'].append(dict(detuning_sd_kHz=sd*1000,gain_sd=gain,mean_F=float(ff.mean()),p05_F=float(np.quantile(ff,.05)),mean_survival=float(s.mean())))
  rows.append(row); print(json.dumps(row),flush=True)
result=dict(stage='D9.2b',seed=seed,samples=n,nominal_candidates=count,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),numpy=np.__version__,scipy=scipy.__version__,scope='81-state longitudinal coupled qutrits, ideal local addressing, simultaneous equal-area tones, fixed nominal phases; no transverse coupling, wrong-tone effects, nuclei or bath. Same 64 draws as D9.2a.',results=rows)
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
