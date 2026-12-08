"""Robust ensemble pulse optimization for R16, not experimental calibration."""
import genesis_r16 as g
import numpy as np, torch, json
from scipy.optimize import minimize
from pathlib import Path
p=Path(__file__).parent; out=json.loads((p/'genesis_r16_results.json').read_text()); N=g.N; D=g.D; R=g.R
# train at nine offsets/scales jointly. 5 kHz and 1% calibration drift.
train=[(d,s) for d in (-.005,0,.005) for s in (.99,1.,1.01)]
ff=g.f[None,:]+torch.tensor([d for d,s in train],dtype=R)[:,None]; scale=torch.tensor([s for d,s in train],dtype=R)
def pulse(v):
    c=g.maxamp*torch.tanh(v.reshape(N,2)); x,y=c.T; x=x[:,None]*scale; y=y[:,None]*scale
    r=torch.sqrt(x[:,:,None]**2+y[:,:,None]**2+ff[None,:,:]**2+1e-30)
    H=x[:,:,None,None,None]*g.X+y[:,:,None,None,None]*g.Y+ff[None,:,:,None,None]*g.Z
    u=torch.cos(np.pi*g.dt*r)[...,None,None]*g.I-1j*(torch.sin(np.pi*g.dt*r)/r)[...,None,None]*H
    while u.shape[0]>1:
        n=u.shape[0]; w=u[1:n//2*2:2]@u[:n//2*2:2]; u=torch.cat((w,u[-1:]),0) if n%2 else w
    return u[0],c
vs=[]; summary=[]
for d,pair in zip(out['gates'],g.pairs):
    v0=torch.atanh(torch.tensor(d['controls'],dtype=R)/g.maxamp).reshape(-1).numpy(); parity=g.bits[:,pair[0]]^g.bits[:,pair[1]]; target=torch.stack([g.I if b==0 else -1j*g.X for b in parity]);
    def obj(v):
        t=torch.tensor(v,dtype=R,requires_grad=True); u,c=pulse(t); ov=torch.einsum('bij,kbij->k',target.conj(),u)/16
        loss=(1-ov.abs()**2).mean()+1e-7*c.square().mean(); loss.backward(); return float(loss.detach()),t.grad.numpy()
    res=minimize(obj,v0,jac=True,method='L-BFGS-B',options={'maxiter':180,'ftol':1e-13,'gtol':1e-9}); v=torch.tensor(res.x,dtype=R); vs.append(v); u,c=pulse(v); summary.append(dict(pair=pair,iterations=res.nit,loss=float(res.fun),controls=c.tolist())); print('trained',pair,res.nit,res.fun,flush=True)
rows=[]
for det,s in [(0,1),(-.005,.99),(.005,1),(.005,1.01),(.0025,1.005),(.01,1), (0,1.01),(0,1.05)]:
    gs=[]; fs=[]
    for v,pair in zip(vs,g.pairs):
        u=g.pulse(v,det,s)[0].numpy(); parity=g.bits[:,pair[0]]^g.bits[:,pair[1]]; target=np.stack([g.I.numpy() if b==0 else -1j*g.X.numpy() for b in parity]); fs.append(float(abs(np.vdot(target,u)/16)**2)); gs.append(g.instrument(u,pair))
    g.KS=gs; r=dict(detuning_kHz=det*1000,amplitude_scale=s,gate_F=fs,cycle50_F=g.run(.005,.001,interval=148)[-1]['F']); rows.append(r); print(r,flush=True)
(p/'genesis_r16_robust.json').write_text(json.dumps(dict(training=train,gates=summary,results=rows),indent=2))
