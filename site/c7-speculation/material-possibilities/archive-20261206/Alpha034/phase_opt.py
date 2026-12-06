"""MODEL ONLY. Local logical Z phase fit; coherent lab propagation, no RWA."""
import json, numpy as np, torch
from scipy.optimize import minimize
from track_fixed import setup_phase_fixed,models
from dynamic_fixed import propagate_lab
from pathlib import Path
torch.set_num_threads(1)
Z=np.array([[1-2*((i>>b)&1) for b in (2,1,0)] for i in range(8)],float)
X=np.kron([[0,1],[1,0]],np.eye(2)); V=np.eye(8,dtype=complex); V[4:,4:]=-1j*X
# A post-gate local Z on each of 3 logical qubits. No conditional phases allowed.
def fit(K):
    c=np.diag(K@V.conj().T); s=np.sum(abs(K)**2); d=8
    def f(p): return (abs(np.sum(c*np.exp(-.5j*Z@p)))**2+s)/72
    ct=torch.tensor(c); zt=torch.tensor(Z); rng=np.random.default_rng(715)
    best=None
    for init in [np.zeros(3),*rng.uniform(-np.pi,np.pi,(7,3))]:
        p=torch.tensor(init,requires_grad=True); opt=torch.optim.Adam([p],lr=.09)
        for _ in range(180):
            opt.zero_grad(); loss=-torch.abs(torch.sum(ct*torch.exp(-.5j*(zt@p))))**2; loss.backward(); opt.step()
        a=p.detach().numpy(); val=f(a)
        if best is None or val>best[0]: best=(val,a)
    r=minimize(lambda p:-f(p),best[1],method='BFGS',tol=1e-11)
    upper=(np.sum(abs(c))**2+s)/72
    return dict(raw=f(np.zeros(3)),local_Z=float(f(r.x)),phases_rad=(r.x%(2*np.pi)).tolist(),arbitrary_diagonal_upper_bound=float(upper),leakage=float(1-s/d),torch_vs_scipy=float(abs(best[0]-f(r.x))))
def main():
    rows=[]
    for name, model in models.items():
        e,M,_=setup_phase_fixed(model); f=np.mean([abs(e[8]-e[10]),abs(e[9]-e[11])]); rate=np.mean([abs(M[8,10]),abs(M[9,11])])
        for B,shape in [(0.5,'sin2'),(2.,'rect'),(2.,'sin2')]:
            T=min(25.,(1 if shape=='rect' else 2)/(2*B*rate)); dt=.000125 if name=='PL6' else .0005
            U=propagate_lab(e,M,B,f,T,shape,dt); K=(np.exp(2j*np.pi*(e-e.mean())*T)[:,None]*U)[4:,4:]
            out=fit(K); row=dict(material=name,B1_mT=B,shape=shape,T_us=T,dt_us=dt,carrier_MHz=f,**out); rows.append(row); print(row,flush=True)
    # sanity tests: ideal gate, known local phases, total leakage surrogate
    assert fit(V)['local_Z']>1-1e-10
    assert fit(np.exp(.5j*Z@np.array([.7,-1.2,2.1]))[:,None]*V)['local_Z']>1-1e-9
    assert abs(fit(.8*V)['local_Z']-.64)<1e-9
    Path('results.json').write_text(json.dumps(dict(status='MODEL ONLY TRL2; coherent; local logical Z ideal; hypothetical second nuclei; cross-sample PL6; J=0',rows=rows,tests=3),indent=2))
if __name__=='__main__': main()