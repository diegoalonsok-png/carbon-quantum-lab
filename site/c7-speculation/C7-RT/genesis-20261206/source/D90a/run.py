"""D9.0a: static full electronic spin-1 benchmark, no pulses or bath."""
import itertools,json,sys
import numpy as np
from scipy.linalg import eigh,expm
from pathlib import Path
D=2870.; C=52.07; gamma=28.025 # MHz/mT; legacy D80 prefactor
seed=6120690; N=128; sigma=.025
geo={'axial':([-3.38865,-3.38865,-3.2103],[11.0577,21.7587,-5.3505]),'oblique':([-3.74535,-3.74535,-1.4268],[-22.65045,-9.45255,4.6371]),'lateral':([-3.9237,1.4268,2.1402],[-7.4907,-22.65045,5.52885])}
z=np.ones(3)/np.sqrt(3); x=np.array([1.,-1.,0])/np.sqrt(2); y=np.cross(z,x); R=np.array([x,y,z])
sx=np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2); sy=np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/np.sqrt(2); sz=np.diag([1.,0.,-1.]); I=np.eye(3)
def embed(i,a):
    out=np.array([[1.]])
    for k in range(4):out=np.kron(out,a if i==k else I)
    return out
S=np.array([[embed(i,a) for a in [sx,sy,sz]] for i in range(4)])
pairs=list(itertools.combinations(range(4),2)); ops=np.array([[S[i,a]@S[j,b] for a in range(3) for b in range(3)] for i,j in pairs]); H0=sum(D*S[i,2]@S[i,2]+(gamma*10+10*i)*S[i,2] for i in range(4))
enc={'SQ':(1,2),'DQ':(0,2)}; bits=np.array(list(itertools.product([1.,-1.],repeat=4))); ids={k:np.array([np.ravel_multi_index(v,(3,)*4) for v in itertools.product(e,repeat=4)]) for k,e in enc.items()}
def ham(p):
    tensors=[]
    for i,j in pairs:
        r=R@(p[j]-p[i]); d=np.linalg.norm(r); u=r/d; tensors.append(C/d**3*(np.eye(3)-3*np.outer(u,u)))
    T=np.array(tensors); H=H0+np.einsum('pa,paij->ij',T.reshape(6,9),ops);return H,T[:,2,2]
def params(H,J,k):
    # logical eigenvalues m=a+b Z; phase corrections from diagonal projection
    q=ids[k]; E=H.diagonal().real[q]; local=E@bits/16; scale=.25 if k=='SQ' else 1.; t=1/(8*scale*abs((J[0]+J[-1])/2)); target=np.exp(-1j*np.pi/4*np.sign(J[0])*(bits[:,0]*bits[:,1]+bits[:,2]*bits[:,3])); return t,local,target
# pairs[0]=(0,1), pairs[-1]=(2,3)
def metric(w,V,H,J,k,t,local,target):
    Q=V[ids[k],:]; A=(Q*np.exp(-2j*np.pi*w*t))@Q.conj().T; A=np.exp(2j*np.pi*t*(bits@local))[:,None]*A
    surv=np.vdot(A,A).real/16; F=(16*surv+abs(np.vdot(target,np.diag(A)))**2)/(16*17); return [float(F),float(surv)]
def stats(a):
    a=np.array(a);return {'mean_F':float(a[:,0].mean()),'p05_F':float(np.quantile(a[:,0],.05)),'min_F':float(a[:,0].min()),'mean_survival':float(a[:,1].mean()),'min_survival':float(a[:,1].min())}
rng=np.random.default_rng(seed); noise=rng.normal(0,sigma/np.sqrt(2),(N,4,3)); out={}; error=0.; herm=0.
for name,(v,tr) in geo.items():
    v=np.array(v);tr=np.array(tr);p=np.array([np.zeros(3),v,tr,tr+v]); H,J=ham(p);w,V=eigh(H); nominal={k:params(H,J,k) for k in enc}; rows={k:{'fixed':[],'phase_calibrated':[],'phase_time_calibrated':[]} for k in enc};o={}
    herm=max(herm,float(np.max(abs(H-H.conj().T))))
    for k,(t,l,target) in nominal.items():
        m=metric(w,V,H,J,k,t,l,target); U=expm(-2j*np.pi*H*t); U2=(V*np.exp(-2j*np.pi*w*t))@V.conj().T;error=max(error,float(np.max(abs(U-U2))));o[k]={'time_ns':t*1000,'nominal_F':m[0],'nominal_survival':m[1]}
    for delta in noise:
        h,j=ham(p+delta);w,V=eigh(h)
        for k,(t,l,target) in nominal.items():
            t1,l1,target1=params(h,j,k)
            rows[k]['fixed'].append(metric(w,V,h,j,k,t,l,target));rows[k]['phase_calibrated'].append(metric(w,V,h,j,k,t,l1,target));rows[k]['phase_time_calibrated'].append(metric(w,V,h,j,k,t1,l1,target))
    for k in enc:o[k].update({key:stats(a) for key,a in rows[k].items()})
    out[name]=o
result={'stage':'D9.0a','seed':seed,'samples_per_geometry':N,'relative_displacement_sigma_nm':sigma,'D_MHz':D,'dipolar_MHz_nm3':C,'axial_field_mT':10,'Zeeman_offsets_MHz':[0,10,20,30],'geometry':geo,'dimension':81,'logical_dimension':16,'max_hermiticity_error':herm,'max_expm_error':error,'results':out,'scope':'Static electronic four-NV point dipole Hamiltonian; ideal local phase corrections, assumed independent axial Zeeman offsets, no pulse synthesis, nuclear, strain, charge or dissipative dynamics. Temperature target 300 K, not simulated bath.'}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
