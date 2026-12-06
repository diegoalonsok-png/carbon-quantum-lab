"""Nuclear-controlled electronic activation, two NVs, longitudinal RWA. MHz, us."""
import numpy as np,json
from scipy.linalg import eigh
from scipy.optimize import differential_evolution
from pathlib import Path
from itertools import product
A=3.03; seed=6120698; rng=np.random.default_rng(seed)
# nuclear bits fixed in secular model; each sector has 9 electronic states (+1,0,-1)^2
m=np.array(list(product([1,0,-1],repeat=2))); n=np.array(list(product([0,1],repeat=2))); i0=4
S=np.diag([1.,0.,-1.]); I=np.eye(3); P=np.array([[0,1,0],[1,0,0],[0,0,0.]])/2; M=np.array([[0,0,0],[0,0,1],[0,1,0.]])/2
p=[np.kron(P,I),np.kron(I,P)]; q=[np.kron(M,I),np.kron(I,M)]
target=np.array([1,1,1,-1]); Jvals={'outer':-.5421073698015015,'bridge':-1.4948402493247035}
def drift(J,mode,err=0):
    # SQ: drive minus transition resonant for n=1, detuning +A for n=0; plus unpopulated.
    if mode=='SQ': d=A*(1-n)[:,None,:]*(m[None,:,:]==-1)
    else: d=-A*((n[:,None,:]==1)*(m[None,:,:]==1)+(n[:,None,:]==0)*(m[None,:,:]==-1))
    return d.sum(-1)+J*m[:,0]*m[:,1]+np.asarray(err)*m.sum(-1)
def U(h,t):
    w,v=np.linalg.eigh(h);return (v*np.exp(-2j*np.pi*t*w)[...,None,:])@v.conj().swapaxes(-1,-2)
def evolution(J,mode,x,err=0,gain=1):
    om,T,t,phi=x; d=drift(J,mode,err); H=np.eye(9)*d[...,None,:]; drive=sum(q)+(sum(p) if mode=='DQ' else 0); # unload uses sign-reversed drive, with drift retained
    load=U(H+om*gain*drive,T); unload=U(H-om*gain*drive,T)
    a=(unload@(np.exp(-2j*np.pi*d*t)[...,None]*load))[...,i0,i0]
    # phi is shared local nuclear Z correction; symmetric nominal geometry
    return a*np.exp(1j*phi*n.sum(-1))
def metric(a):
    s=np.mean(abs(a)**2,axis=-1); F=(4*s+abs(np.sum(a*target,axis=-1))**2)/20;return F,s
rows=[]
for name,J in Jvals.items():
 for mode in ['SQ','DQ']:
  # compare fixed analytic SQ selective pulse (no pulse coupling assumption in its design) with joint optimization
  bounds=[(.15,12),(.03,.65),(0,1.5),(0,2*np.pi)]
  opt=differential_evolution(lambda x:1-metric(evolution(J,mode,x))[0],bounds,seed=seed,popsize=12,maxiter=150,tol=1e-9,polish=True)
  x=opt.x; F,s=metric(evolution(J,mode,x)); cases=[]
  for sd in [0, .005,.05]:
   # independent draws of common electronic offset, gain and fractional J uncertainty; illustrative not measured
   z=rng.normal(size=(256,3)); vals=np.array([metric(evolution(J*(1+.015*a),mode,x,sd*b,1+.005*c)) for a,b,c in z]);cases.append({'detuning_sd_kHz':sd*1000,'mean_F':float(vals[:,0].mean()),'p05_F':float(np.quantile(vals[:,0],.05)),'mean_survival':float(vals[:,1].mean())})
  rows.append(dict(edge=name,J_MHz=J,mode=mode,Rabi_MHz=float(x[0]),load_us=float(x[1]),wait_us=float(x[2]),phase_rad=float(x[3]),total_us=float(2*x[1]+x[2]),nominal_F=float(F),nominal_survival=float(s),evaluations=int(opt.nfev),cases=cases));print(rows[-1],flush=True)
result=dict(stage='D9.5a',seed=seed,A_parallel_MHz=A,model='Two spin-1 electrons and two spin-1/2 nuclei; four conserved nuclear sectors, each 9 electronic states; ideal local selective tones, longitudinal coupling always active, square load and sign-reversed unload; projected nuclear average fidelity with no renormalization; no transverse terms, crosstalk or bath. Errors common to the two sites for detuning and gain; fractional J SD 1.5%; fixed nominal controls. Nominal optimization, not global guarantee.',results=rows)
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
