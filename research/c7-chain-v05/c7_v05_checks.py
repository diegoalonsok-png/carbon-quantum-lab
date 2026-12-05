"""Independent NumPy ODMR forward and coarse-FEM inverse; synthetic robustness only."""
import json
from pathlib import Path
import numpy as np
import torch as T
import c7_spin_strain as spin
import c7_vector_odmr as inv
P=Path(__file__).parent
a=1/np.sqrt(2); S=np.array([[[0,a,0],[a,0,a],[0,a,0]],[[0,-1j*a,0],[1j*a,0,-1j*a],[0,1j*a,0]],np.diag([1,0,-1])],complex)
axes=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
def fwd(B,dT,e):
    f=[]
    for n in axes:
        y=np.sign(n)*np.array([1,-1,0])/np.sqrt(2);x=np.cross(y,n);R=np.stack([x,y,n]);E=R@e@R.T
        sx,sy,sz=np.einsum('ij,jkl->ikl',R,S); xx,yy,zz=E.diagonal();xy,xz,yz=E[0,1],E[0,2],E[1,2]
        ac=lambda u,v:u@v+v@u
        H=(2870-.0742*dT-6420*(xx+yy)+2300*zz)*(sz@sz)+28.025*np.einsum('i,ijk->jk',B,S)
        H+=.5*(-2830*xz+1300*(xx-yy))*ac(sx,sz)+.5*(-2830*yz-2600*xy)*ac(sy,sz)
        H+=.5*(19660*xz-2850*(xx-yy))*(sy@sy-sx@sx)+.5*(19660*yz+5700*xy)*ac(sx,sy)
        en=np.linalg.eigvalsh(H);f.append(en[1:]-en[0])
    return np.array(f)
def main():
    raw=json.loads((P/'chain-results.json').read_text()); rows=raw['mechanics_quantum_sensor']; tensors=[]
    for r in rows:
        for i,e in enumerate(r['strain']):
            e=np.array(e);v,Q=np.linalg.eigh(e)
            assert np.max(abs(Q@np.diag(v)@Q.T-e))<1e-12
            tensors.append(dict(depth_nm=r['depth_nm'],mesh_nm=r['mechanics']['mesh_nm'],site=i,position_nm=raw['points_nm'][i],strain=e.tolist(),components=[e[0,0],e[1,1],e[2,2],e[0,1],e[1,2],e[0,2]],principal_values=v.tolist(),principal_axes_columns=Q.tolist(),free_dof_residual=r['mechanics']['relative_residual']))
    out=[];rng=np.random.default_rng(20261205);maxcheck=0.
    for depth in (0.,24.):
        coarse=np.array(next(r['strain'] for r in rows if r['depth_nm']==depth and r['mechanics']['mesh_nm']==4)); fine=np.array(next(r['strain'] for r in rows if r['depth_nm']==depth and r['mechanics']['mesh_nm']==2))
        for site in range(4):
            B=np.array([1.3,2.1,3.2]);dT=2.
            known=T.stack([spin.strain_hamiltonian(fine[site],i) for i in range(4)])
            maxcheck=max(maxcheck,float(np.max(abs(fwd(B,dT,fine[site])-inv.lines(B,dT,known)))))
        coarseH=T.stack([spin.strain_hamiltonian(coarse[0],i) for i in range(4)])
        for noise in (.01,.05):
            for unknown_strain in (0.,1e-5):
                err=[];fit_res=[]
                for j in range(100):
                    B=np.array([1.3,2.1,3.2])+rng.normal(0,.1,3);dT=rng.uniform(-3.,3.)
                    z=rng.normal(0,unknown_strain,(3,3)); z=(z+z.T)/2
                    obs=fwd(B,dT,fine[0]+z)+rng.normal(0,noise,(4,2))
                    p,_,res=inv.fit(obs,coarseH);err.append(p-np.r_[B,dT]);fit_res.append(res)
                err=np.array(err);mag=np.linalg.norm(err[:,:3],axis=1)*1e3
                out.append(dict(depth_nm=depth,noise_MHz=noise,additional_strain_component_scale=unknown_strain,trials=100,field_vector_RMSE_uT=float(np.sqrt(np.mean(mag**2))),field_vector_p95_uT=float(np.quantile(mag,.95)),temperature_RMSE_K=float(np.sqrt(np.mean(err[:,3]**2))),mean_signed_error_B_uT=(err[:,:3].mean(0)*1e3).tolist(),fit_residual_RMS_MHz=float(np.sqrt(np.mean(np.array(fit_res)**2)))))
    assert maxcheck<1e-8
    result=dict(status='MODEL ONLY; fine 2nm versus coarse 4nm FEM, labelled lines and known field branch; synthetic residual strain and readout noise, not a measured sensitivity',tensor_component_order=['xx','yy','zz','xy','yz','xz'],strain_dimensionless=True,tensors=tensors,independent_numpy_max_error_MHz=maxcheck,ODMR_trials=out,limitations=['same underlying spin Hamiltonian in forward and inverse; independent NumPy forward, coarse strain and added unmodelled residual strain','synthetic noise, no linewidth or line assignment errors','FEM mesh convergence not established; no 1 or 0.5 nm mechanical solve','principal axes nonunique under degenerate eigenvalues'])
    (P/'tensor-odmr-audit.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
