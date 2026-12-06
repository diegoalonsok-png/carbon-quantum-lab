"""Audit existing GENESIS D80/D81 geometry and phase channel, not a design search.
Run with python independent_check.py D80/results.json D81/results.json.
"""
import itertools, json, sys
import numpy as np
import scipy
from scipy.linalg import expm
from pathlib import Path

D=52.07; axis=np.ones(3)/np.sqrt(3); a=.3567
pairs=list(itertools.combinations(range(4),2))
# Order used by historical source, not combinations order.
pairs=[(0,1),(2,3),(0,2),(0,3),(1,2),(1,3)]
z=np.array([[1-2*((i>>k)&1) for k in range(4)] for i in range(16)])
zz=np.array([z[:,i]*z[:,k] for i,k in pairs])
hamming=(z[:,None,:]!=z[None,:,:]).sum(axis=2)

def j(v):
    r=np.linalg.norm(v,axis=-1); s=v@axis
    return D*(r**-3-3*s*s*r**-5)

def gradient(v):
    r=np.linalg.norm(v,axis=-1)[...,None]; s=(v@axis)[...,None]
    return D*(-3*v/r**5-6*s*axis/r**5+15*s*s*v/r**7)

def main():
    b=json.loads(Path(sys.argv[1]).read_text()); c=json.loads(Path(sys.argv[2]).read_text())
    n=np.indices((71,71,71)).reshape(3,-1).T-35
    v=n[n.sum(axis=1)%2==0]*a/2
    r=np.linalg.norm(v,axis=1); v=v[(r>=2)&(r<=6.1)]
    ang=np.degrees(np.arccos(np.clip(np.abs(v@axis)/np.linalg.norm(v,axis=1),0,1)))
    q=np.abs(j(v)); mask=q>=.5
    grad=gradient(v[mask]); vtest=v[mask]
    num=np.stack([(j(vtest+np.eye(3)[k]*1e-5)-j(vtest-np.eye(3)[k]*1e-5))/2e-5 for k in range(3)],axis=1)
    grad_rel=float(np.max(np.linalg.norm(grad-num,axis=1)/np.linalg.norm(grad,axis=1)))
    rng=np.random.default_rng(c['seed']); maxerr=0.; rows=[]
    for g,gg,band in zip(b['results'],c['results'],[(0,10),(20,45),(80,90.0001)]):
        w=np.array(g['vector_nm']); shift=np.array(g['translation_nm']); pos=np.array([w*0,w,shift,shift+w]); t=g['time_ns']/1000
        ix=np.rint(2*pos/a).astype(int); assert np.allclose(pos,ix*a/2) and np.all(ix.sum(axis=1)%2==0)
        ii=np.flatnonzero(mask&(ang>=band[0])&(ang<band[1])); scores=np.linalg.norm(gradient(v[ii]),axis=1)/q[ii]
        selected=float(np.linalg.norm(gradient(w))/abs(j(w))); minscore=float(scores.min()); assert abs(selected-minscore)<1e-10
        couplings=np.array([j(pos[k]-pos[i]) for i,k in pairs]); assert np.max(abs(couplings[2:]*1000-np.array(g['cross_kHz'])))<1e-9
        target=couplings.copy(); target[2:]=0
        draws=rng.normal(size=(c['samples'],4,3)); scenario=[]
        for sigma in (.025,.05):
            pp=pos+draws*sigma/np.sqrt(2); js=np.stack([j(pp[:,k]-pp[:,i]) for i,k in pairs],axis=1)
            phase=(js-target)@zz*np.pi*t/2; u=np.exp(-1j*phase)
            # Kraus operators for independent single-qubit phase flips, enumerated explicitly.
            for T in (100,1000,10000):
                p=-.5*np.expm1(-t/T); ent=np.zeros(len(u))
                for bits in itertools.product((0,1),repeat=4):
                    weight=p**sum(bits)*(1-p)**(4-sum(bits)); signs=np.prod(z[:,np.array(bits,dtype=bool)],axis=1)
                    ent+=weight*np.abs(u@signs)**2
                f=(16+ent)/272
                fk=(16+np.einsum('ni,ij,nj->n',u.conj(),np.exp(-t/T*hamming),u,optimize=True).real)/272
                err=float(np.max(abs(f-fk))); maxerr=max(maxerr,err)
                old=next(x for x in gg['rows'] if x['sigma_nm']==sigma and x['Tphi_us']==T)
                assert abs(float(f.mean())-old['mean'])<1e-12 and abs(float(np.quantile(f,.05))-old['p05'])<1e-12
                scenario.append(dict(sigma_nm=sigma,Tphi_us=T,mean=float(f.mean()),p05=float(np.quantile(f,.05)),max_kraus_kernel_difference=err))
        rows.append(dict(name=g['name'],lattice_valid=True,selected_relative_gradient_per_nm=selected,minimum_band_relative_gradient_per_nm=minscore,scenarios=scenario))
    assert maxerr<1e-12
    print(json.dumps(dict(scope='Existing D80/D81 effective ZZ models only; no optimisation or hardware validation',numpy=np.__version__,scipy=scipy.__version__,lattice_candidates=len(v),gradient_candidates=len(vtest),max_relative_gradient_difference=grad_rel,max_kraus_kernel_difference=maxerr,rows=rows),indent=2))
if __name__=='__main__': main()
