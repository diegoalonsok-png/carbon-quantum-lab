"""D9.2c: bounded differentiable longitudinal four-qutrit control (MHz, us)."""
import json,numpy as np,torch
from itertools import combinations,product
from pathlib import Path
torch.set_num_threads(1); D=torch.float64; C=torch.complex128; K=8; T=2/(np.sqrt(2)*25)
m=np.array(list(product([1,0,-1],repeat=4))); q=np.flatnonzero(np.all(m!=0,axis=1)); bits=torch.tensor(m[q],dtype=D); pairs=list(combinations(range(4),2)); zz=np.array([m[:,i]*m[:,j] for i,j in pairs]); v=np.array([-3.38865,-3.38865,-3.2103]); tr=np.array([11.0577,21.7587,-5.3505]); pos=np.array([np.zeros(3),v,tr,tr+v]); axis=np.ones(3)/np.sqrt(3)
target=torch.exp(1j*torch.pi/4*(bits[:,0]*bits[:,1]+bits[:,2]*bits[:,3])); base=torch.eye(81,dtype=C)[:,q]; seq=[(2,3),(0,1),(2,3),(0,1)]
def draw(seed,n,sd=.05,gain=.005):
 r=np.random.default_rng(seed); p=pos+r.normal(0,.025/np.sqrt(2),(n,4,3)); d=r.normal(size=(n,4)); c=r.normal(size=(n,4)); g0=r.normal(size=(n,1,1)); gt=r.normal(size=(n,1,2)); return assemble(p,sd*d,sd*c,1+gain*g0+gain/2*gt)
def assemble(p,d,c,g):
 r=np.stack([p[...,j,:]-p[...,i,:] for i,j in pairs],axis=-2); n=np.linalg.norm(r,axis=-1); j=52.07*(1-3*(r@axis/n)**2)/n**3; h=j@zz+d@m.T+c@(m*m).T
 return torch.tensor(h,dtype=D),torch.tensor(np.broadcast_to(g,(len(p),4,2)).copy(),dtype=D)
nom=assemble(pos[None],np.zeros((1,4)),np.zeros((1,4)),np.ones((1,4,2)))
def local(a,u,i):
 b=a.reshape(-1,3,3,3,3,16).movedim(i+1,1); shp=b.shape
 return (u@b.reshape(len(a),3,-1)).reshape(shp).movedim(1,i+1).reshape(-1,81,16)
def evolution(h,g,amp,phase,free,sub):
 a=base[None].expand(len(h),-1,-1); dt=T/K/sub; half=torch.exp(-1j*torch.pi*h*dt)[...,None]; p=torch.exp(-2j*torch.pi*h*free/4)[...,None]; eye=torch.eye(3,dtype=C)
 for w,sites in enumerate(seq):
  a=a*p
  for k in range(K):
   us=[]
   for i in sites:
    x=amp[w,k,0]*g[:,i,0]*torch.exp(1j*phase[w,k,0]); y=amp[w,k,1]*g[:,i,1]*torch.exp(1j*phase[w,k,1]); zero=torch.zeros_like(x)
    M=torch.stack([zero,x,zero,x.conj(),zero,y.conj(),zero,y,zero],-1).reshape(-1,3,3); n=torch.sqrt(abs(x)**2+abs(y)**2+1e-24); ang=torch.pi*dt*n
    U=eye-1j*(torch.sin(ang)/n)[:,None,None]*M+((torch.cos(ang)-1)/n**2)[:,None,None]*(M@M); us.append(U)
   for _ in range(sub):
    a=a*half
    for i,u in zip(sites,us): a=local(a,u,i)
    a=a*half
 return a[:,q,:]
def score(a,phi):
 a=a*torch.exp(-1j*(bits@phi))[None,:,None]; s=(abs(a)**2).sum((1,2))/16; t=(a.diagonal(dim1=-2,dim2=-1)*target.conj()).sum(-1); return (16*s+abs(t)**2)/272,s
amp0=torch.tensor(25*np.sin(np.pi*(np.arange(K)+.5)/K)**2,dtype=D)[None,:,None].expand(4,K,2).clone(); ph0=torch.zeros((4,K,2),dtype=D); ph0[2:,:,1]=torch.pi; f0=torch.tensor(.0359273608975165,dtype=D)
with torch.no_grad():
 a=evolution(*nom,amp0,ph0,f0,4)[0]; di=a.diagonal()*target.conj(); phi0=torch.stack([torch.angle((di[bits[:,i]==1]*di[bits[:,i]==-1].conj()).sum())/2 for i in range(4)])
raw=torch.nn.Parameter(torch.logit(amp0/25)); phase=torch.nn.Parameter(ph0.clone()); free_raw=torch.nn.Parameter(torch.logit(f0/.15)); phi=torch.nn.Parameter(phi0.clone()); opt=torch.optim.Adam([raw,phase,free_raw,phi],lr=.012)
train=draw(6120695,8); trace=[]; best=None
for it in range(41):
 amp=25*raw.sigmoid(); free=.15*free_raw.sigmoid(); F,S=score(evolution(*train,amp,phase,free,2),phi); loss=(1-F).mean()+.35*(1-F).max(); val=float(loss.detach())
 if best is None or val<best[0]: best=(val,amp.detach().clone(),phase.detach().clone(),free.detach().clone(),phi.detach().clone(),it)
 if it%10==0: trace.append([it,val,float(F.detach().mean())]); print(trace[-1],flush=True)
 if it<40: opt.zero_grad();loss.backward();opt.step()
_,amp,phase,free,phi,it=best
@torch.no_grad()
def evalset(a,p,f,z,seed,n,sd,gain,sub):
 h,g=nom if seed is None else draw(seed,n,sd,gain); fs=[]; ss=[]
 for i in range(0,len(h),16):
  F,S=score(evolution(h[i:i+16],g[i:i+16],a,p,f,sub),z);fs.extend(F.tolist());ss.extend(S.tolist())
 return dict(mean_F=float(np.mean(fs)),p05_F=float(np.quantile(fs,.05)),min_F=float(np.min(fs)),mean_survival=float(np.mean(ss))),np.array(fs)
rows=[]
for label,a,p,f,z in [('baseline_discretized',amp0,ph0,f0,phi0),('optimized',amp,phase,free,phi)]:
 r=dict(label=label,total_ns=float((4*T+f)*1000),peak_Rabi_MHz=float(a.max()),nominal=evalset(a,p,f,z,None,1,0,0,8)[0],cases=[])
 for seed,n,sd,gain in [(6120694,64,.05,.005),(6120696,128,.05,.005),(6120696,128,.005,.001)]:
  s,F=evalset(a,p,f,z,seed,n,sd,gain,4); s2,F2=evalset(a,p,f,z,seed,n,sd,gain,8);r['cases'].append(dict(seed=seed,n=n,detuning_kHz=1000*sd,gain_sd=gain,**s2,step_max_F_difference=float(np.max(abs(F-F2)))))
 rows.append(r);print(r,flush=True)
out=dict(stage='D9.2c',torch=torch.__version__,numpy=np.__version__,train_seed=6120695,train_samples=8,iterations=40,best_iteration=it,K=K,pulse_ns=T*1000,training_trace=trace,results=rows,control=dict(amplitude_MHz=amp.tolist(),phase_rad=phase.tolist(),free_us=float(free),virtual_Z_rad=phi.tolist()),scope='Four longitudinally coupled spin-1 qutrits, ideal local addressing, bounded per-tone Rabi, piecewise constant pulses, static errors, no transverse terms, wrong-tone drive, nuclei or bath. Fixed nominal/optimized virtual phases.')
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n')
