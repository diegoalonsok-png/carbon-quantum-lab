"""MODEL ONLY: finite nuclear RF and Bayesian syndrome decisions.
Independent Gaussian detuning refreshed each interval; ideal addressing and electron decoupling. R16 MW and reset proxy retained."""
import itertools,json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.hermite import hermgauss
import torch
import genesis_r16 as g
P=Path(__file__).parent; T=148.; T2=20000.; residual=100000.; rabi=.05
sigma=np.sqrt(2*T*(1/T2-1/residual))/T
I=np.eye(2); paulis=[I]+[a.numpy() for a in (g.X,g.Y,g.Z)]
def bloch(mode,amp):
    axes={'none':[], 'XY4':[0,1,0,1], 'XY8':[0,1,0,1,1,0,1,0]}[mode]
    dur=1/(2*rabi); free=(T-len(axes)*dur)/max(len(axes),1)
    seq=[(T,0,0)] if not axes else [(free/2,0,0)]+sum(([(dur,2*np.pi*rabi*amp if ax==0 else 0,2*np.pi*rabi*amp if ax==1 else 0),(free if k<len(axes)-1 else free/2,0,0)] for k,ax in enumerate(axes)),[])
    assert abs(sum(s[0] for s in seq)-T)<1e-9
    B=np.zeros((3,3))
    for n,w in zip(*hermgauss(12)):
        det=np.sqrt(2)*sigma*n; M=np.eye(3)
        for dt,x,y in seq:
            L=np.array([[-1/residual,-det,y],[det,-1/residual,-x],[-y,x,0.]])
            M=expm(dt*L)@M
        B+=w*M/np.sqrt(np.pi)
    return B

def kraus(B):
    def channel(a): return np.trace(a)*I/2+sum(np.trace(p@a)*B[j,i]*q/2 for i,p in enumerate(paulis[1:]) for j,q in enumerate(paulis[1:]))
    J=np.block([[channel(np.outer(I[:,i],I[:,j])) for j in range(2)] for i in range(2)])
    eig,V=np.linalg.eigh(J); assert eig.min()>-1e-10
    ks=[np.sqrt(e)*v.reshape(2,2).T for e,v in zip(eig,V.T) if e>1e-14]
    assert np.allclose(sum(k.conj().T@k for k in ks),I,atol=1e-9)
    return ks

def plan(B,s,q,policy):
    if policy=='hard': return g.synd
    M=np.linalg.matrix_power(B,s); p=np.clip((1-M[0,0]-M[1,1]+M[2,2])/4,0,0.5)
    out={}
    for obs in g.synd:
        score=np.zeros(4)
        for bits in itertools.product((0,1),repeat=3):
            true=(bits[0]^bits[1],bits[1]^bits[2]); w=p**sum(bits)*(1-p)**(3-sum(bits)); w*=np.prod([1-q if a==b else q for a,b in zip(obs,true)])
            score[g.synd[true]]+=w
        out[obs]=int(np.argmax(score))
    return out

def run(B,ks,s,q,dwell,policy):
    nk=kraus(B); ops=[[np.kron(np.eye(2),g.K([a if j==i else I for j in range(3)])) for a in nk] for i in range(3)]
    delta=np.tile(g.freqs,2); d=2*np.pi*(delta[:,None]-delta[None,:]); reset=np.exp(1j*d*dwell)/(1+1j*d*dwell)
    rho=np.outer(g.psi,g.psi.conj()); mapping=plan(B,max(s,1),q,policy)
    def check(r,k):
        a,b=(g.act(x,r)*reset for x in k); return [(1-q)*a+q*b,q*a+(1-q)*b]
    for n in range(1,51):
        for k in ops: rho=sum(g.act(a,rho) for a in k)
        if s and n%s==0:
            new=np.zeros((16,16),complex)
            for i,rr in enumerate(check(rho,ks[0])):
                for j,ss in enumerate(check(rr,ks[1])): new+=g.act(g.C[mapping[i,j]],ss)
            rho=new
    assert abs(np.trace(rho)-1)<1e-9 and np.linalg.eigvalsh(rho).min()>-1e-9
    return float(np.trace(g.P@rho).real),str(mapping)

def main():
    v=[torch.atanh(torch.tensor(x['controls'],dtype=g.R)/g.maxamp).reshape(-1) for x in json.loads((P/'genesis_r16_robust.json').read_text())['gates']]
    rows=[]; plans=[(0,'hard'),(5,'hard'),(10,'hard'),(25,'hard'),(5,'map'),(10,'map'),(25,'map')]
    for mode in ('none','XY4','XY8'):
      for amp in (1.,1.01,1.03):
        B=bloch(mode,amp)
        for det,scale in ((0,1),(.005,1),(.01,1),(0,1.01),(.005,1.01)):
          ks=[g.instrument(g.pulse(x,det,scale)[0].numpy(),pair) for x,pair in zip(v,g.pairs)]
          for dwell in (.005,.02):
            for s,policy in plans:
              f,mapping=run(B,ks,s,.001,dwell,policy)
              rows.append(dict(mode=mode,rf_amp=amp,mw_det_kHz=det*1000,mw_amp=scale,dwell_ns=dwell*1000,spacing=s,policy=policy,F=f,reads=100//s if s else 0,mapping=mapping))
    out={'assumptions':{'interval_us':T,'cycles':50,'residual_T2_us':residual,'baseline_T2_us':T2,'rf_rabi_MHz':rabi,'sigma_rad_per_us':sigma,'read_error':.001},'rows':rows}
    (P/'genesis_r18_rf_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print('cases',len(rows))
    for mode in ('none','XY4','XY8'):
      for s,policy in plans:
        a=[x for x in rows if x['mode']==mode and x['spacing']==s and x['policy']==policy]
        print(mode,s,policy,'min5',round(100*min(x['F'] for x in a if x['dwell_ns']==5),5),'min20',round(100*min(x['F'] for x in a if x['dwell_ns']==20),5),'nom',round(100*next(x['F'] for x in a if x['dwell_ns']==5 and x['rf_amp']==x['mw_amp']==1 and x['mw_det_kHz']==0),5))
if __name__=='__main__':main()
