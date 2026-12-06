"""D9.1b: independent-qutrit control comparison; MHz, microseconds."""
import json,numpy as np,scipy
from pathlib import Path
from scipy.integrate import solve_ivp
rng=np.random.default_rng(6120693);q=[0,2];V=np.tile(np.eye(2),(4,1,1));V[1]=[[0,1],[1,0]]
def drives(t,T,f,c):
    u=min(t/T,1-1e-12)
    if f=='sequential':
        k=int(3*u);g=1.5/T*np.sin(np.pi*(3*u-k))**2
        return (g,0) if k!=1 else (0,g)
    g=np.sin(np.pi*u)**2/(np.sqrt(2)*T)
    if f=='shaped':g*= (1+c*np.cos(2*np.pi*u))/(1-c/2)
    return g,g
def H(t,T,f,c,d,b,a,split=0):
    h=np.zeros(d.shape+(3,3),complex);h[...,0,0]=b+d;h[...,2,2]=b-d
    gp,gm=drives(t,T,f,c);e=np.exp(2j*np.pi*split*t) if split else 0
    h[...,0,1]=gp*a[...,0]+gm*a[...,1]*e;h[...,2,1]=gm*a[...,1]+gp*a[...,0]*np.conj(e)
    h[...,1,0]=h[...,0,1].conj();h[...,1,2]=h[...,2,1].conj();return h
def evolve(T,f,c,d,b,a,steps=96):
    u=np.broadcast_to(np.eye(3,dtype=complex),d.shape+(3,3)).copy()
    for k in range(steps):
        w,v=np.linalg.eigh(H((k+.5)*T/steps,T,f,c,d,b,a));u=((v*np.exp(-2j*np.pi*w[...,None,:]*T/steps))@v.conj().swapaxes(-1,-2))@u
    return u
def cross(T,f,c,d,b,a,split,tol):
    dims=d.shape+(3,3);u=np.broadcast_to(np.eye(3,dtype=complex),dims).copy()
    s=solve_ivp(lambda t,y:(-2j*np.pi*(H(t,T,f,c,d,b,a,split)@y.reshape(dims))).ravel(),(0,T),u.ravel(),method='DOP853',rtol=tol,atol=tol/100,max_step=T/96);assert s.success;return s.y[:,-1].reshape(dims)
def A(u,T,d):return np.exp(2j*np.pi*T*np.stack([d,-d],axis=-1))[...,None]*u[...,q,:][...,q]
def phase(a):return np.exp(-1j*np.angle(np.diagonal(a@V.swapaxes(-1,-2),axis1=-2,axis2=-1)))
def metric(a,p):
    a=a*p[...,None];s=np.sum(abs(a)**2,axis=(-1,-2))/2;f=abs(np.sum(V*a,axis=(-1,-2)))**2
    return (16*np.prod(s,axis=-1)+np.prod(f,axis=-1))/(16*17),np.prod(s,axis=-1)
def noise(n):return rng.normal(size=(n,4)),rng.normal(size=(n,4)),rng.normal(size=(n,1,1)),rng.normal(size=(n,1,2))
def evaluate(cand,draw,sd,gain,steps):
    spacing,T,f,c=cand;d=(np.arange(4)-1)*spacing;z,b,g,m=draw
    p=phase(A(evolve(T,f,c,d,np.zeros(4),np.ones((4,2)),steps),T,d));a=np.broadcast_to(1+gain*g+gain/2*m,(len(z),4,2));a=A(evolve(T,f,c,d+sd*z,sd*b,a,steps),T,d)
    return (*metric(a,p),metric(a,phase(a))[0])
train=noise(16);held=noise(128);candidates=[]
for spacing in [10,20,30,100]:
    d=(np.arange(4)-1)*spacing
    for f,cs in [('sine2',[0]),('sequential',[0]),('shaped',[-.9,-.3,.3,.9])]:
        for T in [.18,.22,.26,.30,.34,.38]:
            for c in cs:
                a=A(evolve(T,f,c,d,np.zeros(4),np.ones((4,2)),96),T,d);F,_=metric(a,phase(a));candidates.append((float(F),(spacing,T,f,c)))
selected=[]
for f in ['sine2','sequential','shaped']:
    pool=sorted([x for x in candidates if x[1][2]==f],reverse=True)[:4];selected.append(max((float(np.quantile(evaluate(x[1],train,.05,.005,96)[0],.05)),x) for x in pool)[1][1])
selected.append((10,.3,'sine2',0));results=[]
for i,cand in enumerate(selected):
    spacing,T,f,c=cand;d=(np.arange(4)-1)*spacing;zero=np.zeros(4);amp=np.ones((4,2));split=2*(28.025*10+spacing)
    a=A(cross(T,f,c,d,zero,amp,split,1e-9),T,d);a2=A(cross(T,f,c,d,zero,amp,split,1e-11),T,d);F,S=metric(a,phase(a))
    row=dict(label='D9.1a reference' if i==3 else f,spacing_MHz=spacing,pulse_ns=T*1000,shape_c=c,peak_Rabi_MHz=2*max(max(drives(t,T,f,c)) for t in np.linspace(0,T,1001)),timing_budget_ns=(.23058162822204437+2*T)*1000,nominal_wrong_tone_F=float(F),nominal_survival=float(S),nominal_solver_error=float(np.max(abs(a-a2))),heldout=[])
    for sd,gain in [(.005,.001),(.02,.005),(.05,.005)]:
        F,S,I=evaluate(cand,held,sd,gain,128);F2,S2,I2=evaluate(cand,held,sd,gain,256)
        row['heldout'].append(dict(detuning_sd_kHz=sd*1000,global_gain_sd=gain,mean_F=float(F2.mean()),p05_F=float(np.quantile(F2,.05)),min_F=float(F2.min()),mean_survival=float(S2.mean()),step_convergence_max_F=float(np.max(abs(F-F2))),ideal_sample_phase_p05=float(np.quantile(I2,.05))))
    results.append(row);print(row,flush=True)
out=dict(stage='D9.1b',seed=6120693,numpy=np.__version__,scipy=scipy.__version__,nominal_candidates=len(candidates),training_samples=16,heldout_samples=128,selection='Top four nominal per family then training P05 at 50 kHz/0.5%; same held-out draws; reference not reselected',scope='Independent qutrits; fixed nominal phases; nominal wrong-tone integration; held-out tone-selective RWA. Ideal sample phase diagnostic is not a physical echo. No interactions, bath, nuclei or full gate.',results=results)
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n')
