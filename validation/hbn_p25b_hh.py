"""P25B: 4 physical spin model = two independent e-n pairs. Units us, MHz.
MODEL ONLY. Ideal frame changes, perfect parking decoupling, no cross-pair coupling.
No optical reset model: optional abstract replacement channel, nuclear phase backaction.
"""
import numpy as np, scipy, torch, json, itertools
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from pathlib import Path
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex)
P=(I,X,Y,Z); k=np.kron; I4=np.eye(4); sp=(X+1j*Y)/2; sm=sp.T.conj()
D0=0.019878679574 # MHz nm^3, electron/13C point dipole
nu=.53525 # 50 mT nuclear Larmor MHz
seed=20261208; np.random.seed(seed); torch.manual_seed(seed); torch.set_num_threads(1)
def liouv(H,t1,t2):
    L=-1j*(k(I4,H)-k(H.T,I4))
    for q in range(2):
        g1=1/t1[q]; gp=1/t2[q]-g1/2
        assert gp>=0
        for a,rate in [(sp,g1/2),(sm,g1/2),(Z,gp/2)]:
            C=np.sqrt(rate)*(k(a,I) if q==0 else k(I,a)); B=C.conj().T@C
            L+=k(C.conj(),C)-.5*(k(I4,B)+k(B.T,I4))
    return L
def apply(S,r): return (S@r.reshape(-1,order='F')).reshape((4,4),order='F')
def ptr(r,q): return np.trace(r.reshape(2,2,2,2),axis1=1-q,axis2=3-q)
def unitary_super(U): return k(U.conj(),U)
def hh(d,theta,delta,t=None,noiseless=False,backend='scipy'):
    th=np.deg2rad(theta); D=D0/d**3; az=D*(1-3*np.cos(th)**2); ax=-3*D*np.sin(th)*np.cos(th)
    if t is None: t=1/abs(ax)
    # electron dressed basis: Sz_lab -> X/2; nucleus in Z basis.
    H0=2*np.pi*((nu+delta)*k(Z,I)/2+nu*k(I,Z)/2)
    H=H0+2*np.pi*(az*k(X,Z)+ax*k(X,X))/4
    # undo known single-spin precession, correct iSWAP transfer phase
    R=np.diag([1,1j*np.sign(ax)]); U=k(R,R)@expm(1j*H0*t)
    L=liouv(H,[100,1e7],[150,1e6]) if not noiseless else -1j*(k(I4,H)-k(H.T,I4))
    E=expm(L*t) if backend=='scipy' else torch.linalg.matrix_exp(torch.tensor(L*t)).numpy()
    return unitary_super(U)@E,t,ax,az
Lidle=liouv(np.zeros((4,4)),[100,1e7],[38,1e6])
def reset(r,err):
    n=ptr(r,1); n=(1-err)*n+err*Z@n@Z
    return k(np.diag([1,0]),n)
def ptm(fn): return np.array([[np.trace(a@fn(b)).real/2 for b in P] for a in P])
def metrics(M):
    # Choi via action on |i><j|; normalized, no physical reference spin
    def f(a): return sum(np.trace(b@a)/2 * sum(M[i,j]*P[i] for i in range(4)) for j,b in enumerate(P))
    J=sum(k(np.eye(2)[i:i+1].T@np.eye(2)[j:j+1],f(np.eye(2)[i:i+1].T@np.eye(2)[j:j+1])) for i in range(2) for j in range(2))/2
    fe=np.trace(M)/4; fe2=fe**2
    return dict(Favg_1q=float((2*fe+1)/3),Favg_2q=float((4*fe2+1)/5),Fe_1q=float(fe),choi_min=float(np.linalg.eigvalsh(J).min()),tp_error=float(np.max(abs(M[0]-[1,0,0,0]))))
def trial(E,t,hold,pol,reset_err=None):
    n=np.diag([pol,1-pol]); holdE=expm(Lidle*hold); baseE=expm(Lidle*(hold+2*t))
    def mem(a):
        r=apply(holdE,apply(E,k(a,n)))
        if reset_err is not None: r=reset(r,reset_err)
        return ptr(apply(E,r),0)
    def base(a): return ptr(apply(baseE,k(a,n)),0)
    def pause(a): return ptr(apply(holdE,k(a,n)),0)
    return metrics(ptm(mem)),metrics(ptm(base)),metrics(ptm(pause))
def main():
    rows=[]; checks=[]
    for d,theta,delta in itertools.product([.85,.95,1.,1.2,2.],[30,45,60],[0,.0025,.01]):
        E,t,ax,az=hh(d,theta,delta)
        Et,*_=hh(d,theta,delta,backend='torch'); checks.append(np.max(abs(E-Et)))
        for hold,pol,reset_err in itertools.product([0,10,30,60,100,300,1000],[.5,.99,1.],[None,0.,.01]):
            m,b,p=trial(E,t,hold,pol,reset_err)
            rows.append(dict(d_nm=d,theta_deg=theta,detuning_kHz=delta*1000,t_transfer_us=t,hold_us=hold,total_us=hold+2*t,polarization_population=pol,reset_phase_error=reset_err,A_zx_kHz=ax*1000,A_zz_kHz=az*1000,memory=m,idle_equal_time=b,idle_pause_only=p))
    # optimize timing and dressed detuning on noiseless single-pass channel, then evaluate noisy roundtrip
    opt=[]
    for d in [.85,.95,1.,1.2,2.]:
        for theta in [30,45,60]:
            E,t,ax,az=hh(d,theta,0)
            def score(t0,delta):
                G,*_=hh(d,theta,delta,t0,True)
                n=np.diag([1,0]); M=ptm(lambda a:ptr(apply(G,k(a,n)),1))
                return metrics(M)['Favg_1q']
            candidates=[]
            for delta in np.linspace(-.003,.003,13):
                res=minimize_scalar(lambda x:-score(x,delta),bounds=(.8*t,1.2*t),method='bounded',options={'xatol':.001})
                candidates.append((-res.fun,res.x,delta))
            f,t0,delta=max(candidates); E,*_=hh(d,theta,delta,t0)
            for hold in [30,60,100,300,1000]:
                m,b,p=trial(E,t0,hold,.99,.01)
                opt.append(dict(d_nm=d,theta_deg=theta,detuning_kHz=delta*1000,t_transfer_us=t0,hold_us=hold,noiseless_single_pass_Favg=f,memory=m,idle_equal_time=b,idle_pause_only=p))
    # independent unitary sanity for ideal RWA, perfect memory and no hold
    G=expm(-1j*np.pi/4*(k(X,X)+k(Y,Y))); R=np.diag([1,1j]); G=unitary_super(k(R,R)@G)
    n=np.diag([1,0]); test=metrics(ptm(lambda a:ptr(apply(G,apply(G,k(a,n))),0)))
    assert abs(test['Favg_2q']-1)<1e-12
    assert max(checks)<1e-8
    assert min(r[key]['choi_min'] for r in rows for key in ['memory','idle_equal_time','idle_pause_only'])>-1e-9
    assert max(r[key]['tp_error'] for r in rows for key in ['memory','idle_equal_time','idle_pause_only'])<1e-9
    result=dict(model='P25B direct NOVEL/HH two independent pairs, 4 physical spins, MODEL ONLY TRL2',date='2026-12-08',seed=seed,versions=dict(numpy=np.__version__,scipy=scipy.__version__,torch=torch.__version__),parameters=dict(T_K=300,B_mT=50,T1e_us=100,T2e_us=38,T2_dressed_us=150,T1n_us=1e7,T2n_us=1e6),validation=dict(max_scipy_torch_superoperator_difference=float(max(checks)),ideal_roundtrip=test),rows=rows,optimized=opt)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2))
    print(len(rows),len(opt),result['validation'])
    for r in rows:
        if r['d_nm']==.95 and r['theta_deg']==45 and r['detuning_kHz']==0 and r['polarization_population']==.99 and r['reset_phase_error'] in [None,.01]:
            print(r['hold_us'],r['reset_phase_error'],*[round(100*r[key]['Favg_2q'],3) for key in ['memory','idle_equal_time','idle_pause_only']])
if __name__=='__main__': main()
