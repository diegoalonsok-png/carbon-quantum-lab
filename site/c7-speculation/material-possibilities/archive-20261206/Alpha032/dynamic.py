import numpy as np, json
from scipy.linalg import eigh
from scipy.optimize import linear_sum_assignment
from pathlib import Path
from track import models, GE, build_full_hamiltonian, Svec, Ivec_half

def setup(model):
 D,E,g1,g2,a1,a2=model
 n=[dict(I=.5,gamma_n_MHz_per_T=g,A_MHz=np.diag(a)) for g,a in [(g1,a1),(g2,a2)]]
 k=lambda a,b,c:np.kron(np.kron(a,b),c)
 M=(GE*k(Svec[0],np.eye(2),np.eye(2))-g1*k(np.eye(3),Ivec_half[0],np.eye(2))-g2*k(np.eye(3),np.eye(2),Ivec_half[0]))/1000
 prev=np.eye(12)
 for B in np.linspace(5,20,61):
  H,_,_=build_full_hamiltonian((0,0,B/1000),D,E,GE,n)
  e,v=eigh(H); r,c=linear_sum_assignment(-abs(prev.conj().T@v)**2); v=v[:,c[np.argsort(r)]]; e=e[c[np.argsort(r)]]; prev=v
 return e, v.conj().T@M@v

def propagate(e,M,B1,f,T,shape,dt):
 N=int(np.ceil(T/dt)); h=T/N; U=np.eye(12,dtype=complex)
 # Exact exponential of instantaneous midpoint Hamiltonian, no RWA.
 for start in range(0,N,1024):
  t=(np.arange(start,min(start+1024,N))+.5)*h
  env=np.ones_like(t) if shape=='rect' else np.sin(np.pi*t/T)**2
  H=np.diag(e-e.mean())[None,:,:]+(B1*env*np.cos(2*np.pi*f*t))[:,None,None]*M[None,:,:]
  w,v=np.linalg.eigh(H); P=(v*np.exp(-2j*np.pi*h*w)[:,None,:])@v.conj().transpose(0,2,1)
  for p in P: U=p@U
 return U,N

def metrics(U):
 P=abs(U)**2; active=[8,9,10,11]; dest=[10,11,8,9]; idle=[4,5,6,7]
 return dict(active_mean=float(np.mean(P[dest,active])),active_worst=float(np.min(P[dest,active])),idle_change_max=float(max(1-P[i,i] for i in idle)),outside_active_max=float(max(1-P[active,i].sum() for i in active)),unitarity=float(np.max(abs(U.conj().T@U-np.eye(12)))))
if __name__=='__main__':
 rows=[]
 for name,model in models.items():
  e,M=setup(model); f=np.mean([abs(e[8]-e[10]),abs(e[9]-e[11])]); rate=np.mean([abs(M[8,10]),abs(M[9,11])]);
  for B1 in [.5,2.]:
   for shape in ['rect','sin2']:
    nominal=1/(2*B1*rate)*(2 if shape=='sin2' else 1); T=min(5.,nominal)
    u,n=propagate(e,M,B1,f,T,shape,.001); v,m=propagate(e,M,B1,f,T,shape,.0005); a,b=metrics(u),metrics(v)
    row=dict(material=name,B1_mT=B1,carrier_MHz=float(f),shape=shape,duration_us=float(T),nominal_pi_us=float(nominal),capped=bool(nominal>5),steps=m,**b,refinement_max_population_difference=float(np.max(abs(abs(u)**2-abs(v)**2))))
    rows.append(row); print(row,flush=True)
 Path(__file__).with_name('results.json').write_text(json.dumps(dict(status='MODEL ONLY TRL2',assumptions='positive diagonal tensors; second nuclei hypothetical; PL6 cross-sample D/E; J=0 assumed; no noise; 20 mT axial; 5 us cap; peak B1 equal; population diagnostics, not gate fidelity',rows=rows),indent=2))