"""D9.3a direct DQ-drive feasibility screen, projected 16-state longitudinal model. MHz, us."""
import json, numpy as np
from itertools import product,combinations
from pathlib import Path
from scipy.optimize import minimize_scalar
from scipy.linalg import expm
m=np.array(list(product([1,-1],repeat=4))); pairs=list(combinations(range(4),2)); zz=np.array([m[:,i]*m[:,j] for i,j in pairs]); v=np.array([-3.38865,-3.38865,-3.2103]); tr=np.array([11.0577,21.7587,-5.3505]); pos=np.array([np.zeros(3),v,tr,tr+v]); axis=np.ones(3)/np.sqrt(3); target=np.exp(1j*np.pi/4*(m[:,0]*m[:,1]+m[:,2]*m[:,3])); ix=[(np.flatnonzero(m[:,i]==1),np.flatnonzero(m[:,i]==-1)) for i in range(4)]
def draw(seed,n,sd=.05,gain=.005):
 r=np.random.default_rng(seed); p=pos+r.normal(0,.025/np.sqrt(2),(n,4,3)); d=r.normal(0,sd,(n,4)); g=1+gain*r.normal(size=(n,1))+gain/2*r.normal(size=(n,4));return make(p,d,g)
def make(p,d,g):
 r=np.stack([p[...,j,:]-p[...,i,:] for i,j in pairs],-2); n=np.linalg.norm(r,axis=-1); j=52.07*(1-3*(r@axis/n)**2)/n**3;return j@zz+d@m.T,g
nom=make(pos[None],np.zeros((1,4)),np.ones((1,4)))
def sim(h,g,T,free,shape,pattern,centered,steps):
 a=np.broadcast_to(np.eye(16,dtype=complex),(len(h),16,16)).copy(); dt=T/steps; half=np.exp(-1j*np.pi*h*dt)[...,None]; frac=[.125,.25,.25,.25,.125] if centered else [.25,.25,.25,.25,0]
 for k,sites in enumerate([(2,3),(0,1),(2,3),(0,1)]):
  a*=np.exp(-2j*np.pi*h*free*frac[k])[...,None]
  for l in range(steps):
   a*=half; w=1 if shape=='square' else 2*np.sin(np.pi*(l+.5)/steps)**2
   for i in sites:
    x,y=ix[i]; angle=np.pi*w*g[:,i,None,None]/(2*steps); co=np.cos(angle); si=-1j*np.sin(angle); p=np.exp(1j*pattern[k]); aa=a[:,x,:].copy();bb=a[:,y,:].copy();a[:,x,:]=co*aa+si*p*bb;a[:,y,:]=si*p.conjugate()*aa+co*bb
   a*=half
 a*=np.exp(-2j*np.pi*h*free*frac[-1])[...,None];return a
def phase(a):
 diag=np.diag(a)*target.conj(); ph=[np.angle(np.sum(diag[x]*diag[y].conj()))/2 for x,y in ix];return np.exp(-1j*m@ph)
def score(a,p):
 tr=np.sum(a[:,np.arange(16),np.arange(16)]*p*target.conj(),axis=1);return (16+abs(tr)**2)/272
patterns={'same':[0,0,0,0],'reverse':[0,0,np.pi,np.pi],'quadrature':[0,0,np.pi/2,np.pi/2]}; train=draw(6120730,32); hold=[draw(6120731,128),draw(6120732,128)]; rows=[]
for peak in [5,10,15,20,25]:
 candidates=[]
 for shape in ['square','sine2']:
  T=(1 if shape=='square' else 2)/(2*peak); hi=min(.55,1-4*T)
  if hi<0:continue
  for pat,angles in patterns.items():
   for centered in [False,True]:
    def fn(f):
     a=sim(*nom,T,f,shape,angles,centered,8);return score(a,phase(a[0]))[0]
    fs=np.linspace(0,hi,11); f=fs[np.argmax([fn(x) for x in fs])]; lo=max(0,f-.04);up=min(hi,f+.04); f=float(minimize_scalar(lambda x:-fn(x),bounds=(lo,up),method='bounded').x) if up>lo else float(f)
    a=sim(*nom,T,f,shape,angles,centered,24); p=phase(a[0]); F=score(sim(*train,T,f,shape,angles,centered,24),p); candidates.append((float(np.quantile(F,.05)),shape,pat,centered,T,f))
 if not candidates:continue
 _,shape,pat,centered,T,f=max(candidates); angles=patterns[pat]; a=sim(*nom,T,f,shape,angles,centered,96);p=phase(a[0]); stats=[]
 for ensemble in hold:
  F=score(sim(*ensemble,T,f,shape,angles,centered,48),p); G=score(sim(*ensemble,T,f,shape,angles,centered,96),p);stats.append(dict(mean=float(G.mean()),p05=float(np.quantile(G,.05)),minimum=float(G.min()),step_difference=float(np.max(abs(F-G)))))
 row=dict(peak_Rabi_MHz=peak,shape=shape,pattern=pat,centered=centered,pulse_ns=T*1000,free_ns=f*1000,total_ns=(f+4*T)*1000,nominal_F=float(score(a,p)[0]),holdouts=stats,candidates=len(candidates));rows.append(row);print(json.dumps(row),flush=True)
H=np.diag(nom[0][0]).astype(complex); T=.02
for i in (2,3):
 x,y=ix[i]; H[x,y]+=1/(4*T); H[y,x]+=1/(4*T)
U=expm(-2j*np.pi*H*T); h=nom[0][0]; a=np.eye(16,dtype=complex); dt=T/256; ph=np.exp(-1j*np.pi*h*dt)[:,None]
for k in range(256):
 a*=ph
 for i in (2,3):
  x,y=ix[i];co=np.cos(np.pi/512);si=-1j*np.sin(np.pi/512);aa=a[x].copy();bb=a[y].copy();a[x]=co*aa+si*bb;a[y]=si*aa+co*bb
 a*=ph
out=dict(stage='D9.3a',seed_train=6120730,seed_holdout=[6120731,6120732],n_train=32,n_holdout_each=128,axial_residual_sd_kHz=50,global_gain_sd=.005,independent_gain_sd=.0025,relative_position_sd_nm=.025,constant_H_check_max_error=float(np.max(abs(a-U))),scope='Projected 16-state DQ model, all six longitudinal couplings, ideal independently addressed direct DQ drives, static errors. No auxiliary state, transverse tensor, crosstalk, resonator dynamics or bath; not physical gate validation.',results=rows)
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n')
