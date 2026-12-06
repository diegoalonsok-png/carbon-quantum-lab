"""D9.2a: four coupled spin-1 qutrits with longitudinal coupling and finite ideal local pulses. MHz, us."""
import numpy as np,json,scipy
from scipy.optimize import minimize_scalar
from pathlib import Path
from itertools import combinations,product
seed=6120694; rng=np.random.default_rng(seed); v=np.array([-3.38865,-3.38865,-3.2103]); tr=np.array([11.0577,21.7587,-5.3505]); pos=np.array([np.zeros(3),v,tr,tr+v]); z=np.ones(3)/np.sqrt(3)
pairs=list(combinations(range(4),2)); m=np.array(list(product([1,0,-1],repeat=4))); q=np.flatnonzero(np.all(m!=0,axis=1)); zz=np.array([m[:,i]*m[:,j] for i,j in pairs]); bits=m[q]; target=np.exp(1j*np.pi/4*(bits[:,0]*bits[:,1]+bits[:,2]*bits[:,3])); base=np.eye(81,dtype=complex)[:,q]
idx={(i,s):(np.flatnonzero(m[:,i]==s),np.flatnonzero(m[:,i]==0)) for i in range(4) for s in [1,-1]}
def couplings(p):
 r=np.stack([p[...,j,:]-p[...,i,:] for i,j in pairs],axis=-2);n=np.linalg.norm(r,axis=-1);return 52.07*(1-3*(r@z/n)**2)/n**3
J=couplings(pos); t0=1/(8*abs(J[0]));
def pulse(a,h,sites,T,gain,steps):
 dt=T/(3*steps);ph=np.exp(-1j*np.pi*h*dt)[...,None]
 for sign in [1,-1,1]:
  for k in range(steps):
   a*=ph;theta=np.pi/steps*np.sin(np.pi*(k+.5)/steps)**2
   for i in sites:
    x,y=idx[i,sign];aa=a[:,x,:].copy();bb=a[:,y,:].copy();g=gain[:,i,0 if sign==1 else 1,None,None];co=np.cos(theta*g);si=-1j*np.sin(theta*g);a[:,x,:]=co*aa+si*bb;a[:,y,:]=si*aa+co*bb
   a*=ph
 return a
seqs={'free':([],1),'global_echo':([(0,1,2,3),(0,1,2,3)],2),'pair_echo':([(2,3),(0,1),(2,3),(0,1)],4),'fast_pair_echo':([(2,3),(0,1),(2,3),(0,1)],4)}
def simulate(j,d,c,g,T,free,seq,steps):
 h=j@zz+d@m.T+c@(m*m).T;a=np.broadcast_to(base,(len(j),81,16)).copy();pulses,n=seqs[seq];p=np.exp(-2j*np.pi*h*free/n)[...,None]
 for k in range(n):
  a*=p
  if pulses:a=pulse(a,h,pulses[k],T,g,steps)
 return a[:,q,:]
def phases(a):
 di=np.diag(a)*target.conj();angles=[]
 for i in range(4):
  p=np.flatnonzero(bits[:,i]==1);n=np.flatnonzero(bits[:,i]==-1);angles.append(np.angle(np.sum(di[p]*di[n].conj()))/2)
 return np.exp(-1j*bits@np.array(angles))
def metric(a,p):
 a=a*p[None,:,None];s=np.sum(abs(a)**2,axis=(1,2))/16;tr=np.sum(a[:,np.arange(16),np.arange(16)]*target.conj(),axis=1);return (16*s+abs(tr)**2)/272,s
def nominal(seq,T,free,steps):
 a=simulate(J[None],np.zeros((1,4)),np.zeros((1,4)),np.ones((1,4,2)),T,free,seq,steps);p=phases(a[0]);return metric(a,p)[0][0],p
out=[];n=64;delta=rng.normal(0,.025/np.sqrt(2),(n,4,3));js=couplings(pos+delta);d=rng.normal(size=(n,4));c=rng.normal(size=(n,4));g0=rng.normal(size=(n,1,1));gt=rng.normal(size=(n,1,2))
for seq in seqs:
 cand=[]
 for T in ([0.] if seq=='free' else [.03,.06,.09] if seq=='fast_pair_echo' else [.12,.15,.18]):
  hi=1-len(seqs[seq][0])*T
  for f in np.linspace(0,min(.55,hi),21):
   F,p=nominal(seq,T,f,8);cand.append((F,T,f))
 _,T,f=max(cand);hi=min(.55,1-len(seqs[seq][0])*T);opt=minimize_scalar(lambda x:-nominal(seq,T,x,16)[0],bounds=(max(0,f-.035),min(hi,f+.035)),method='bounded',options={'xatol':1e-8});f=float(opt.x);fn,p=nominal(seq,T,f,32);f64,p64=nominal(seq,T,f,64)
 row={'sequence':seq,'pulse_ns':T*1000,'free_ns':f*1000,'total_ns':(f+len(seqs[seq][0])*T)*1000,'peak_Rabi_MHz':3/T if T else 0,'nominal_F':float(f64),'nominal_convergence_F':float(abs(fn-f64)),'cases':[]}
 for sd,gain in [(0,0),(.005,.001),(.05,.005)]:
  gg=np.broadcast_to(1+gain*g0+gain/2*gt,(n,4,2));a=simulate(js,sd*d,sd*c,gg,T,f,seq,32);F,S=metric(a,p64);row['cases'].append({'detuning_sd_kHz':sd*1000,'gain_sd':gain,'mean_F':float(F.mean()),'p05_F':float(np.quantile(F,.05)),'mean_survival':float(S.mean())})
 print(json.dumps(row),flush=True);out.append(row)
result={'stage':'D9.2a','seed':seed,'samples':n,'dimension':81,'logical_dimension':16,'nominal_J_MHz':J.tolist(),'ideal_free_ns':t0*1000,'relative_position_sigma_nm':.025,'pulse_sequences':{k:[list(x) for x in val[0]] for k,val in seqs.items()},'numpy':np.__version__,'scipy':scipy.__version__,'scope':'Four coupled spin-1 qutrits with all six longitudinal SzSz terms, ideal independent local microwave addressing, fixed nominal Z phases, static Gaussian errors. No transverse dipolar tensor, wrong-tone effects, nuclei or dissipation. Nominal grid plus local search; total time includes inversion windows but not prep/readout.','results':out}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
