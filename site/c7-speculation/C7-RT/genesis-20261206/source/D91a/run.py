"""D9.1a: finite two-tone DQ inversion; independent electronic qutrits.
MHz, microseconds. No interspin coupling during pulses; not a CZ simulation."""
import numpy as np, json, scipy
from scipy.integrate import solve_ivp
from pathlib import Path
seed=6120691; target=1; gamma=28.025; q=[0,2]; I=np.eye(2); X=np.array([[0,1],[1,0]]); V=np.stack([I,X,I,I]); rng=np.random.default_rng(seed)
def H(t,T,shape,d,c,a,split=0):
    h=np.zeros(d.shape+(3,3),complex);h[...,0,0]=c+d;h[...,2,2]=c-d
    g=(1 if shape=='square' else 2*np.sin(np.pi*t/T)**2 if shape=='sine2' else 1-.6*np.cos(2*np.pi*t/T))/(2*np.sqrt(2)*T)
    e=np.exp(2j*np.pi*split*t) if split else 0
    h[...,0,1]=g*(a[...,0]+a[...,1]*e);h[...,2,1]=g*(a[...,1]+a[...,0]*np.conj(e));h[...,1,0]=h[...,0,1].conj();h[...,1,2]=h[...,2,1].conj();return h
def evolve(T,shape,d,c,a,steps=96):
    u=np.broadcast_to(np.eye(3,dtype=complex),d.shape+(3,3)).copy()
    for k in range(steps):
        w,v=np.linalg.eigh(H((k+.5)*T/steps,T,shape,d,c,a));u=((v*np.exp(-2j*np.pi*w[...,None,:]*T/steps))@v.conj().swapaxes(-1,-2))@u
    return u
def cross(T,shape,d,c,a,split,tol):
    dims=d.shape+(3,3);u=np.broadcast_to(np.eye(3,dtype=complex),dims).copy()
    sol=solve_ivp(lambda t,y:(-2j*np.pi*(H(t,T,shape,d,c,a,split)@y.reshape(dims))).ravel(),(0,T),u.ravel(),method='DOP853',rtol=tol,atol=tol/100);assert sol.success;return sol.y[:,-1].reshape(dims)
def A(u,T,d):return np.exp(2j*np.pi*T*np.stack([d,-d],axis=-1))[...,None]*u[...,q,:][...,q]
def phase(a):return np.exp(-1j*np.angle(np.diagonal(a@V.conj().swapaxes(-1,-2),axis1=-2,axis2=-1)))
def metric(a,p):
    a=a*p[...,None];s=np.sum(abs(a)**2,axis=(-1,-2))/2;f=abs(np.sum(V.conj()*a,axis=(-1,-2)))**2
    return (16*np.prod(s,axis=-1)+np.prod(f,axis=-1))/(16*17),np.prod(s,axis=-1),(2*s+f)/6
def stats(a,p):
    f,s,fi=metric(a,p);return dict(mean_F=float(np.mean(f)),p05_F=float(np.quantile(f,.05)),min_F=float(np.min(f)),mean_survival=float(np.mean(s)),p05_survival=float(np.quantile(s,.05)),mean_site_F=np.mean(fi,axis=0).tolist())
out=[];n=64;zero=np.zeros(4);amp=np.ones((4,2))
for spacing in [10,20,30,100]:
    d=(np.arange(4)-target)*spacing; candidates=[]
    for shape in ['square','sine2','cosine']:
        for T in np.linspace(.08,.38,31):
            a=A(evolve(T,shape,d,zero,amp),T,d);f=metric(a,phase(a))[0];candidates.append((float(f),float(T),shape))
    f,T,shape=max(candidates);split=2*(gamma*10+target*spacing)
    u=cross(T,shape,d,zero,amp,split,1e-8);a=A(u,T,d);p=phase(a);u2=cross(T,shape,d,zero,amp,split,1e-10)
    dd=d+rng.normal(0,.05,(n,4));cm=rng.normal(0,.05,(n,4));aa=np.broadcast_to(1+rng.normal(0,.005,(n,1,1))+rng.normal(0,.0025,(n,1,2)),(n,4,2))
    # held-out integration in tone-selective RWA, validated separately at nominal point with cross-tone terms
    u3=evolve(T,shape,dd,cm,aa,steps=256);a3=A(u3,T,d);p3=phase(A(evolve(T,shape,d,zero,amp,steps=256),T,d));r=dict(spacing_MHz=spacing,shape=shape,T_ns=T*1000,peak_Rabi_per_tone_MHz=(1 if shape=='square' else 2 if shape=='sine2' else 1.6)/(np.sqrt(2)*T),nominal_rwa_F=f,nominal_cross_tone=stats(a[None],p),held_out_tone_selective=stats(a3,p3),cross_convergence=float(np.max(abs(u-u2))),interaction_plus_two_pulses_ns=230.58162822204437+2000*T)
    print(json.dumps(r),flush=True);out.append(r)
result=dict(stage='D9.1a',seed=seed,samples_per_spacing=n,nominal_candidates=372,target_site=target,numpy=np.__version__,scipy=scipy.__version__,uncertainty={'axial_MHz_sd':.05,'common_MHz_sd':.05,'global_gain_sd':.005,'tone_gain_sd':.0025},scope='Four independent electronic qutrits; microwave RWA; held-out tone-selective approximation; wrong-tone terms checked at nominal point only. Fixed nominal virtual phases. No dipolar interactions during pulses, counter-rotating terms, nuclei or bath. Timing sum is a budget, not a complete gate.',results=out)
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
