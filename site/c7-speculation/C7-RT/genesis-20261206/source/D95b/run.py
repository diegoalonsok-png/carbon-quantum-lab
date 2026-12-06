"""Ramsey-like conditional activation (SQ), full two-electron logical sectors; MHz, us."""
import numpy as np,json
from scipy.optimize import differential_evolution
from pathlib import Path
from itertools import product
A=3.03; seed=6120699; rng=np.random.default_rng(seed)
b=np.array(list(product([0,1],repeat=2))); n=b.copy(); tar=np.array([1,1,1,-1]); I=np.eye(2); X=np.array([[0,1],[1,0.]])
D0=np.array([-.5421073698015015,-1.4948402493247035]); eye=np.eye(4)
def Hdiag(J,err):return (A*(1-n)[:,None,:]+np.asarray(err))*b[None,:,:] @ np.ones(2) +J*b[:,0]*b[:,1]
def U(H,t):
 w,v=np.linalg.eigh(H);return (v*np.exp(-2j*np.pi*t*w)[...,None,:])@v.conj().swapaxes(-1,-2)
def drive(phi):
 x=np.array([[0,np.exp(1j*phi)],[np.exp(-1j*phi),0]])/2;return np.kron(x,I)+np.kron(I,x)
def model(J,x,err=0,gain=1):
 om,p1,p2,r1,r2,g,phase,z=x; T1=p1/om; T2=p2/om
 d=Hdiag(J,err); H=eye*d[...,None,:]; V1=om*gain*drive(0); V2=om*gain*drive(phase)
 # pulse area p (cycles), two Ramsey waiting intervals and central interaction.
 a=U(H+V1,T1)[...,0];a*=np.exp(-2j*np.pi*d*r1);a=(U(H+V2,T2)@a[...,None])[...,0];a*=np.exp(-2j*np.pi*d*g);a=(U(H-V2,T2)@a[...,None])[...,0];a*=np.exp(-2j*np.pi*d*r2);a=(U(H-V1,T1)@a[...,None])[...,0];a=a[...,0]*np.exp(1j*z*n.sum(-1));s=np.mean(abs(a)**2);F=(4*s+abs(np.sum(a*tar))**2)/20
 return F,s,2*(T1+T2)+r1+r2+g
rows=[]; draws=rng.normal(size=(512,3))
for name,J in zip(['outer','bridge'],D0):
 for cap in [1.,2.]:
  def loss(x):
   F,s,t=model(J,x);return 1-F+10*max(0,t-cap)**2
  opt=differential_evolution(loss,[(5,25),(.05,.7),(.05,.7),(0,.5),(0,.5),(0,1.2),(-np.pi,np.pi),(-np.pi,np.pi)],seed=seed,popsize=12,maxiter=180,polish=True,tol=1e-8)
  x=opt.x;F,s,t=model(J,x); cases=[]
  for sd in [.005,.05]:
   vals=np.array([model(J*(1+.015*a),x,sd*b,1+.005*c)[:2] for a,b,c in draws]);cases.append(dict(detuning_sd_kHz=sd*1000,mean_F=float(vals[:,0].mean()),p05_F=float(np.quantile(vals[:,0],.05)),mean_survival=float(vals[:,1].mean())))
  row=dict(edge=name,cap_us=cap,J_MHz=float(J),parameters=dict(zip(['Rabi_MHz','area1_cycles','area2_cycles','Ramsey1_us','Ramsey2_us','interaction_us','relative_phase_rad','local_nuclear_phase_rad'],x.tolist())),total_us=t,nominal_F=float(F),nominal_survival=float(s),evaluations=int(opt.nfev),cases=cases);rows.append(row);print(row,flush=True)
result=dict(stage='D9.5b',seed=seed,A_parallel_MHz=A,samples=512,scope='Conserved nuclear sectors, two electronic SQ levels, ideal independent local addressing, longitudinal J active throughout, Ramsey composite load/unload, shared nominal local nuclear phase. Common detuning and gain, 1.5% fractional J SD, no bath or transverse terms. Nominal differential evolution, soft time constraint; not global guarantee.',results=rows)
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
