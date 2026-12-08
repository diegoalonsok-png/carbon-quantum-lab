"""R16 MODEL ONLY: secular four-spin Hamiltonian, coherent MW optimization,
exact syndrome Kraus maps, stochastic optical phase kick. MHz and us.
Nuclear basis rotations, corrections, and final decoder ideal. No optical
excited-state dynamics, transverse hyperfine terms, or moire interface."""
import numpy as np, torch, json, itertools
from scipy.optimize import minimize
from pathlib import Path
torch.set_num_threads(1)
D=torch.complex128; R=torch.float64
X=torch.tensor([[0,1],[1,0]],dtype=D); Y=torch.tensor([[0,-1j],[1j,0]],dtype=D); Z=torch.diag(torch.tensor([1,-1],dtype=D)); I=torch.eye(2,dtype=D)
A=np.array([3.05,.413,.089]); bits=np.array(list(itertools.product([0,1],repeat=3))); freqs=(1-2*bits)@A/2
f=torch.tensor(freqs,dtype=R); T=24.; N=144; dt=T/N; maxamp=1.5
pairs=[(0,1),(1,2)]
def pulse(v, offset=0., scale=1.):
    c=maxamp*torch.tanh(v.reshape(N,2)); x,y=scale*c.T; ff=f+offset
    r=torch.sqrt(x[:,None]**2+y[:,None]**2+ff[None,:]**2+1e-30)
    H=x[:,None,None,None]*X+y[:,None,None,None]*Y+ff[None,:,None,None]*Z
    u=torch.cos(np.pi*dt*r)[...,None,None]*I-1j*(torch.sin(np.pi*dt*r)/r)[...,None,None]*H
    while u.shape[0]>1:
        n=u.shape[0]; w=u[1:n//2*2:2]@u[:n//2*2:2]; u=torch.cat((w,u[-1:]),0) if n%2 else w
    return u[0],c

def optimize(pair):
    parity=bits[:,pair[0]]^bits[:,pair[1]]
    target=torch.stack([I if b==0 else -1j*X for b in parity]); rng=np.random.default_rng(16+pair[0]); v0=rng.normal(0,.07,N*2)
    def obj(v):
        p=torch.tensor(v,dtype=R,requires_grad=True); u,c=pulse(p); ov=torch.einsum('bij,bij->',target.conj(),u)/16
        loss=1-ov.abs()**2+1e-6*c.square().mean(); loss.backward(); return float(loss.detach()),p.grad.numpy()
    res=minimize(obj,v0,jac=True,method='L-BFGS-B',options={'maxiter':450,'ftol':1e-13,'gtol':1e-8,'maxls':25})
    with torch.no_grad(): u,c=pulse(torch.tensor(res.x,dtype=R)); u=u.numpy(); c=c.numpy()
    overlap=abs(np.vdot(target.numpy(),u)/16)**2; prob=np.abs(u[np.arange(8),parity,0])**2
    print('gate',pair,'process',overlap,'min readout',prob.min(),'iterations',res.nit,flush=True)
    return u,dict(pair=pair,process_fidelity=float(overlap),worst_parity_probability=float(prob.min()),iterations=int(res.nit),duration_us=T,peak_rabi_MHz=float(np.linalg.norm(c,axis=1).max()),controls=c.tolist())
K=lambda ops: np.kron(np.kron(ops[0],ops[1]),ops[2]); h=(X+Z).numpy()/np.sqrt(2); ident=I.numpy(); z=Z.numpy(); R2=np.eye(2)
def instrument(u,pair):
    H=K([h if j in pair else ident for j in range(3)])
    return [np.kron(R2,H@np.diag(u[:,m,0])@H) for m in range(2)]
plus=np.ones(2)/np.sqrt(2); minus=np.array([1,-1])/np.sqrt(2)
psi=np.r_[np.kron(np.kron(plus,plus),plus),np.kron(np.kron(minus,minus),minus)]/np.sqrt(2)
Zops=[np.kron(R2,K([z if j==k else ident for j in range(3)])) for k in range(3)]
C=[np.eye(16)]+Zops; synd={(0,0):0,(1,0):1,(1,1):2,(0,1):3}
P=sum(np.outer(c@psi,(c@psi).conj()) for c in C); assert np.allclose(P@P,P)
def act(k,r): return k@r@k.conj().T

def run(us,q,t2=20000.,idle=False,interval=100.):
    delta=np.tile(freqs,2); d=2*np.pi*(delta[:,None]-delta[None,:]); dwell=us
    reset=np.exp(1j*d*dwell)/(1+1j*d*dwell)
    rho=np.outer(psi,psi.conj()); rows=[]; phase_p=(1-np.exp(-interval/t2))/2
    for n in range(1,51):
        for op in Zops: rho=(1-phase_p)*rho+phase_p*act(op,rho)
        if not idle:
            def check(r,ks):
                a,b=(act(k,r)*reset for k in ks)
                return [(1-q)*a+q*b,q*a+(1-q)*b]
            new=np.zeros((16,16),complex)
            for i,rr in enumerate(check(rho,KS[0])):
                for j,ss in enumerate(check(rr,KS[1])): new+=act(C[synd[i,j]],ss)
            rho=new
        assert abs(np.trace(rho)-1)<1e-9 and np.min(np.linalg.eigvalsh(rho))>-1e-9
        if n in (1,10,20,30,40,50): rows.append(dict(cycle=n,F=float(np.trace(P@rho).real)))
    return rows
if __name__=='__main__':
    out={'assumptions':dict(A_MHz=A.tolist(),pulse_us=T,segments=N,T2_us=20000,phase_interval_us=100,model='secular, ideal nuclear controls, exponential reset proxy; not full optical model')}
    g=[optimize(p) for p in pairs]; KS=[instrument(u,p) for (u,_),p in zip(g,pairs)]; out['gates']=[d for u,d in g]
    for ks in KS: assert np.allclose(sum(k.conj().T@k for k in ks),np.eye(16),atol=1e-10)
    out['idle']=run(0,0,idle=True); print('idle',out['idle'][-1],flush=True)
    out['runs']=[]
    for q in (.001,.005,.05):
        for ns in (0,1,5,10,20,50,100):
            rows=run(ns/1000,q); out['runs'].append(dict(q=q,dwell_ns=ns,rows=rows)); print(q,ns,rows[-1],flush=True)
    Path(__file__).with_name('genesis_r16_results.json').write_text(json.dumps(out,indent=2))
