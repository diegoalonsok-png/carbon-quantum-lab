"""MODEL ONLY. Full 64-operator channel, 12-state lab Hamiltonian, secular dressed bath.
Rates are scenario inputs, not same-device calibration. Units MHz, us, mT.
"""
import numpy as np,json
from scipy.linalg import expm
from pathlib import Path
from track_fixed import setup_phase_fixed, models
from benchmark_corrected import Svec,Ivec_half
P=Path(__file__).parent
Z=np.array([[1-2*((i>>b)&1) for b in (2,1,0)] for i in range(8)])
V=np.eye(8,dtype=complex); V[4:,4:]=-1j*np.kron([[0,1],[1,0]],np.eye(2))
k=lambda a,b,c:np.kron(np.kron(a,b),c)
I=np.eye(2); I3=np.eye(3); idx=np.arange(12)
def bath(e,v,t1,tpe,tpn1,tpn2,temp=300):
    # Independent dressed transitions, detailed balance, high-T pair-rate scale.
    x,y=[v.conj().T@k(s,I,I)@v for s in Svec[:2]]
    w=abs(x)**2+abs(y)**2
    q=np.zeros((12,12))
    for i in range(12):
        for j in range(i):
            lo,hi=sorted((i,j),key=lambda n:e[n]); r=w[lo,hi]/t1
            a=(e[hi]-e[lo])/(20836.619123*temp)
            q[lo,hi]=r/(1+np.exp(-a)); q[hi,lo]=r/(1+np.exp(a))
    out=q.sum(axis=0); q-=np.diag(out)
    decay=(out[:,None]+out[None,:])/2
    for op,t in [(k(Svec[2],I,I),tpe),(k(I3,Ivec_half[2],I),tpn1),(k(I3,I,Ivec_half[2]),tpn2)]:
        z=np.diag(v.conj().T@op@v).real
        decay+=(z[:,None]-z[None,:])**2/t
    np.fill_diagonal(decay,0)
    return q,decay

def run(row,block,noise=True):
    name=row['material']; sign=row['sign']; D,E,g1,g2,a1,a2=models[name]
    e,M,v=setup_phase_fixed((D,E,g1,g2,[sign*x for x in a1],a2)); e=e-e.mean()
    T=row['T_us']; B=row['B1_mT']; f=row['carrier_MHz']; dt=row['dt_us']; N=int(np.ceil(T/dt)); h=T/N
    rates=(5500.,390.,1000.,1000.) if name=='NV' else (146.,4.62,13.,1000.)
    q,decay=bath(e,v,*rates) if noise else (np.zeros((12,12)),np.zeros((12,12)))
    rho=np.zeros((8,8,12,12),complex); a,b=np.indices((8,8)); rho[a,b,a+4,b+4]=1
    rho=rho.reshape(64,12,12); cache={}
    for start in range(0,N,block):
        n=min(block,N-start); t=(np.arange(start,start+n)+.5)*h
        drv=B*np.sin(np.pi*t/T)**2*np.cos(2*np.pi*f*t)
        w,u=np.linalg.eigh(np.diag(e)[None]+drv[:,None,None]*M[None]); ps=(u*np.exp(-2j*np.pi*h*w)[:,None,:])@u.conj().transpose(0,2,1)
        U=np.eye(12,dtype=complex)
        for p in ps: U=p@U
        if n not in cache: cache[n]=(expm(q*n*h/2),np.exp(-decay*n*h/2))
        pop,coh=cache[n]
        def diss(r):
            d=r[:,idx,idx]@pop.T; r*=coh; r[:,idx,idx]=d; return r
        rho=diss(rho); rho=U@rho@U.conj().T; rho=diss(rho)
    rho=rho.reshape(8,8,12,12)
    target=(np.exp(-2j*np.pi*e[4:]*T)*np.exp(.5j*(Z@row['retuned']['phase_rad'])))[:,None]*V
    r=rho[:,:,4:,4:]; fe=np.einsum('ai,ijab,bj->',target.conj(),r,target).real/64
    surv=np.trace(r[np.arange(8),np.arange(8)],axis1=1,axis2=2).real.mean()
    choi=rho.transpose(0,2,1,3).reshape(96,96)/8
    ev=np.linalg.eigvalsh((choi+choi.conj().T)/2)
    return dict(material=name,sign=sign,noise=noise,block=block,dt_us=h,T_us=T,rates_us=rates if noise else None,Favg=(8*fe+surv)/9,Fe=fe,survival=surv,choi_trace=float(np.trace(choi).real),choi_min_eig=float(ev.min()),choi_hermiticity=float(np.max(abs(choi-choi.conj().T))),archived_coherent=row['retuned']['Favg'])
if __name__=='__main__':
    rows=json.loads((P/'coherent_input.json').read_text())['rows']; out=[]
    for row in rows:
        for block,noise in [(32,False),(32,True),(16,True)]:
            r=run(row,block,noise); print(json.dumps(r),flush=True); out.append(r)
        assert abs(out[-3]['Favg']-row['retuned']['Favg'])<1e-8
        assert all(abs(r['choi_trace']-1)<1e-8 and r['choi_min_eig']>-1e-8 for r in out[-3:])
        (P/'results.json').write_text(json.dumps(out,indent=2))