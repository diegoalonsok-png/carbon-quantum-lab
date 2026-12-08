"""GENESIS R15 — hypothetical parameter study, not a calibrated 300 K device.
Finite RF pulses (effective nuclear rotating-frame Hamiltonian), Pauli twirl,
noisy ideal stabilizer readouts, reset disturbances, Bayesian adaptive decoder.
All frequencies Hz, times seconds. Python 3, numpy, torch. Seed fixed.
"""
import itertools, json, numpy as np, torch
from pathlib import Path
torch.set_num_threads(1)
D=torch.complex128
I=torch.eye(2,dtype=D); X=torch.tensor([[0,1],[1,0]],dtype=D); Y=torch.tensor([[0,-1j],[1j,0]],dtype=D); Z=torch.diag(torch.tensor([1,-1],dtype=D))
PA=torch.stack([I,X,Z,Y]); MASK=list(itertools.product(range(8),repeat=2)); ix={s:i for i,s in enumerate(MASK)}
S=np.array(MASK); good=np.array([x.bit_count()%2==0 and z.bit_count()<=1 for x,z in MASK],float)
shift=np.array([[ix[x^a,z^b] for x,z in MASK] for a,b in MASK]); corr=[ix[0,z] for z in (0,1,2,4)]
sy=np.array([[(z&1)^((z>>1)&1),((z>>1)&1)^((z>>2)&1)] for x,z in MASK]);
T=100e-6; CHECK=20e-6; RABI=100e3; DET=2000.; AMP=.003; T2=0.020

def rf_probs(rabi=RABI,det=DET,amp=AMP,dd=True,ns=4096,seed=17,t2=T2):
    # Independent draws each cycle; detuning includes residual longitudinal hyperfine shift.
    rng=np.random.default_rng(seed); d=torch.tensor(rng.normal(0,det,ns)); a=torch.tensor(rng.normal(0,amp,ns));
    def evolution(t,phase=None):
        H=d[:,None,None]*Z
        if phase is not None: H=H+(rabi*(1+a))[:,None,None]*(np.cos(phase)*X+np.sin(phase)*Y)
        return torch.matrix_exp(-1j*np.pi*t*H)
    U=I.expand(ns,2,2).clone()
    if dd:
        tp=1/(2*rabi); gap=(T-8*tp)/8; assert gap>=0
        U=evolution(gap/2)@U
        for j,ph in enumerate([0,np.pi/2,0,np.pi/2,np.pi/2,0,np.pi/2,0]):
            U=evolution(tp,ph)@U; U=evolution(gap if j<7 else gap/2)@U
    else: U=evolution(T)@U
    p=(torch.einsum('aij,nji->na',PA,U).abs().square()/4).mean(0).numpy()
    # Additional effective independent Markov phase channel; not a pulse-resolved Lindblad bath.
    z=(1-np.exp(-T/t2))/2; p=(1-z)*p+z*p[[2,3,0,1]]
    assert np.isclose(p.sum(),1,atol=1e-10); return p

def channel(p,common=0.):
    # p per-spin in order I,X,Z,Y; identical independent channels for the three nuclei.
    weights=np.array([np.prod([p[((x>>k)&1)+2*((z>>k)&1)] for k in range(3)]) for x,z in MASK]);
    w=(1-common)*weights+common*weights[shift[ix[0,7]]]; A=np.zeros((64,64));
    for k in range(64): A[shift[k],np.arange(64)]+=w[k]
    assert np.allclose(A.sum(0),1); return A

def project(v,b,m,q): return v*np.where(sy[:,b]==m,1-q,q)
def round_branches(v,R,q):
    for m,n in itertools.product(range(2),repeat=2):
        yield (m,n),R@project(R@project(v,0,m,q),1,n,q)
# Greedy decoder scores the probability of no residual phase error, rather than
# directly optimizing the final 50-cycle fidelity. It has no hidden-error access.
clean=np.array([z==0 and x.bit_count()%2==0 for x,z in MASK],float)
def choose(v):
    opts=[v[shift[k]] for k in corr]; return max(opts,key=lambda w: clean@w)
def run(p,pc=.00005,q=.005,mode='adaptive',rz=.000125,rx=.000025):
    R=channel(np.array([(1-rx)*(1-rz),rx*(1-rz),(1-rx)*rz,rx*rz]),pc)
    idle=channel(p); v=np.eye(64)[0]; counts=0.; rows=[]
    for cycle in range(1,51):
        w=idle@v; out=np.zeros(64)
        if mode=='encoded_idle': out=w
        else:
            for m,u in round_branches(w,R,q):
                counts+=2*u.sum(); one=choose(u)
                two=sum((choose(z) for _,z in round_branches(u,R,q)),np.zeros(64))
                # Compare conditional expected clean score, no knowledge of true error.
                repeat=mode=='double' or (mode=='adaptive' and clean@two>clean@one+1e-15)
                if repeat: counts+=2*u.sum(); out+=two
                else: out+=one
        v=out; assert np.isclose(v.sum(),1,atol=1e-10) and v.min()>-1e-12
        if cycle in (1,10,20,30,40,50): rows.append(dict(cycle=cycle,F=float(good@v),clean=float(clean@v),readouts=float(counts),time_ms=float((cycle*T+counts*CHECK)*1000)))
    return rows

def bare(p,n):
    v=np.array([1.,0,0,0]);
    for _ in range(n): v=np.array([sum(p[j]*v[i^j] for j in range(4)) for i in range(4)])
    return float(v[0])

def verify_parity():
    # Ideal ancilla parity extraction via controlled X in the X basis: U=P+ I+P- X.
    K=lambda a,b,c: torch.kron(torch.kron(a,b),c)
    for P in (K(X,X,I),K(I,X,X)):
        ident=torch.eye(8,dtype=D); pp=(ident+P)/2; pm=(ident-P)/2
        U=torch.kron(pp,I)+torch.kron(pm,X); assert torch.allclose(U.conj().T@U,torch.eye(16,dtype=D))
        # Check induced Kraus operators for electron initially |0>.
        assert torch.allclose(U[0::2,0::2],pp) and torch.allclose(U[1::2,0::2],pm)
    for mode in ('single','double','adaptive','encoded_idle'):
        assert abs(run(np.array([1.,0,0,0]),0,0,mode,0,0)[-1]['F']-1)<1e-12

if __name__=='__main__':
    verify_parity(); p0=rf_probs(dd=False); p=rf_probs(); p2=rf_probs(ns=8192)
    modes=('encoded_idle','single','double','adaptive'); print('PAULI (I X Z Y)',p0,p,p2)
    results={'assumptions':{'T_us':100,'check_us':20,'rabi_Hz':RABI,'detuning_sigma_Hz':DET,'amp_sigma':AMP,'T2_s':T2,'q':.005,'reset_common_per_check':.00005,'reset_z':.000125,'reset_x':.000025},'pauli_free':p0.tolist(),'pauli_xy8':p.tolist(),'pauli_xy8_8192':p2.tolist(),'bare_free':{n:bare(p0,n) for n in (1,10,20,30,40,50)},'bare_xy8':{n:bare(p,n) for n in (1,10,20,30,40,50)},'runs':{m:run(p,mode=m) for m in modes},'sweep':[]}
    for pc in (0,.00005,.00025,.0005,.001,.005):
        for q in (.005,.03,.15):
            results['sweep'].append(dict(pc=pc,q=q,**{m:run(p,pc,q,m)[-1] for m in modes[1:]}))
    results['target_sweep']=[]
    for t2 in (.02,.05,.1,1.):
        pt=rf_probs(t2=t2)
        for q,pc,rx,rz in ((.005,.00005,.000025,.000125),(.001,.00001,.00001,.00005)):
            rr=run(pt,pc,q,'adaptive',rz,rx)[-1]
            results['target_sweep'].append(dict(T2_s=t2,q=q,pc=pc,rx=rx,rz=rz,**rr))
    for m,r in results['runs'].items(): print(m,r[-1])
    for s in results['sweep']: print(s['pc'],s['q'],[(m,round(s[m]['F']*100,4),round(s[m]['readouts'],2)) for m in modes[1:]])
    Path(__file__).with_name('genesis_r15_results.json').write_text(json.dumps(results,indent=2))
