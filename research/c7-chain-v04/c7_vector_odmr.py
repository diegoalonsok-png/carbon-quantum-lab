"""Track B only. Spin-1 ODMR frequency reference, no graphene. Known local perturbation matrices are inputs, NOT inferred C7 strain tensors. No measured data."""
import pathlib,json
import numpy as np
import torch as T
from scipy.optimize import least_squares
import c7_integrated as base
P=pathlib.Path(__file__).parent
axes=T.tensor([[1.,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
Z=T.stack([base.spin(n) for n in axes]); Z2=Z@Z
zero=T.zeros((4,3,3),dtype=base.c)
# local phenomenological ZFS slope, MHz/K; not a strain coefficient
slope=-.0742

def lines(B,dT,known=zero):
    b=T.as_tensor(B,dtype=T.float64); known=T.as_tensor(known,dtype=base.c)
    assert known.shape==(4,3,3) and float((known-known.mH).abs().max())<1e-12
    H=(base.D+slope*dT)*Z2+base.gamma*base.spin(b)+known
    e=T.linalg.eigvalsh(H); return (e[:,1:]-e[:,:1]).numpy()

def fit(y,known=zero):
    # Local inversion only; assumes labelled lines and prior bias sign/branch near this seed.
    fun=lambda p:(lines(p[:3],p[3],known)-y).ravel()
    sol=least_squares(fun,[1.1,2.,3.,0.],xtol=1e-12,ftol=1e-12,gtol=1e-12,diff_step=1e-5)
    assert sol.success
    sv=np.linalg.svd(sol.jac,compute_uv=False)
    return sol.x,sv,float(np.linalg.norm(sol.fun))

def main():
    B=np.array([1.3,2.1,3.2]);dT=2.; clean=lines(B,dT)
    assert np.max(abs(lines(-B,dT)-clean))<1e-10
    assert np.max(abs(lines([0,0,0],0)-2870))<1e-10
    # Independent NumPy diagonalization with separately constructed spin-1 matrices.
    s=1/np.sqrt(2); S=np.array([[[0,s,0],[s,0,s],[0,s,0]],[[0,-1j*s,0],[1j*s,0,-1j*s],[0,1j*s,0]],np.diag([1,0,-1])],complex)
    ref=[]
    for n in axes.numpy():
        a=np.einsum('i,ijk->jk',n,S); h=(2870+slope*dT)*a@a+28.025*np.einsum('i,ijk->jk',B,S); e=np.linalg.eigvalsh(h);ref.append(e[1:]-e[0])
    err=float(np.max(abs(clean-np.array(ref)))); assert err<1e-9
    p,sv,res=fit(clean);assert np.max(abs(p-np.r_[B,dT]))<1e-7 and sv[-1]>1e-3
    # Known artificial perturbation, NOT strain calibration: common longitudinal shift exactly confounds temperature if unknown.
    delta=.5; common=delta*Z2
    assert np.max(abs(lines(B,dT,common)-lines(B,dT+delta/slope)))<1e-9
    # Synthetic known transverse term in one family, demonstrates lifting of degeneracy, no C7 claim.
    ax=axes[0]; u=T.tensor([1.,-1,0])/np.sqrt(2); v=T.linalg.cross(ax,u); E=.5
    perturb=zero.clone();perturb[0]=E*(base.spin(u)@base.spin(u)-base.spin(v)@base.spin(v))
    split=lines([0,0,0],0,perturb);assert abs(split[0,1]-split[0,0]-2*E)<1e-9
    rng=np.random.default_rng(20261205);est=[]; sigma=.01
    for _ in range(100):est.append(fit(clean+rng.normal(0,sigma,(4,2)))[0])
    dif=np.array(est)-np.r_[B,dT]; rmse=np.sqrt(np.mean(dif**2,axis=0))
    data=dict(status='MODEL ONLY, Track B all-diamond, 0 prototypes. Labelled frequencies and known local perturbations; local branch near known bias; no ODMR contrast/linewidth, sensitivity or calibrated strain',torch=T.__version__,axes=axes.tolist(),B_mT=B.tolist(),delta_T_K=dT,lines_MHz=clean.tolist(),fitted_B_mT_and_delta_T_K=p.tolist(),jacobian_singular_values=sv.tolist(),fit_residual_MHz=res,independent_numpy_max_error_MHz=err,synthetic_10kHz_line_error_trials=100,RMSE_B_mT_and_T_K=rmse.tolist(),zero_field_common_D_MHz=lines([0,0,0],0,common).tolist(),synthetic_transverse_E_MHz=E,synthetic_transverse_lines_MHz=split.tolist(),unknown_strain_and_B_T_dimension=10,observed_max_lines=8,checks=['time reversal B sign ambiguity','zero field degeneracy','NumPy spin-1 cross-check','local labelled inversion rank 4','unknown common D shift confounds temperature','synthetic known transverse splitting'])
    (P/'vector-odmr.json').write_text(json.dumps(data,indent=2));print(json.dumps(data,indent=2))
if __name__=='__main__':main()
