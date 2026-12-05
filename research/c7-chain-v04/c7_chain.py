"""Track B conditional chain; no transport, EBIE kinetics, capture or fabricated yield.
Run OPENBLAS_NUM_THREADS=1 python c7_chain.py > chain-results.json.
"""
import json,math
import numpy as np
import torch as T
import c7_geometry as g
from scipy.constants import physical_constants
M=12*physical_constants["atomic mass constant energy equivalent in MeV"][0]*1000
ME=physical_constants["electron mass energy equivalent in MeV"][0]*1000
def recoil(E): return 2000*E*(E+2*ME)/M
import c7_fem3d as fem
import c7_spin_strain as spin
import c7_vector_odmr as odmr

def diffusion(h,depth,sink):
    xyz,body,solid=g.grid(h,depth);init=g.source(xyz,body);p=g.reference(h,depth,sink)
    survive=float(p.sum()); cross=float(p[xyz[...,1]>0].sum()); assert 0<survive<=1+1e-10 and float(p.min())>=-1e-12
    if sink==0: assert abs(survive-1)<1e-9
    return dict(mesh_nm=h,depth_nm=depth,sink_factor=sink,initial_removed=float(init[~solid].sum()),survival=survive,cross_mass=cross,cross_given_survival=cross/survive,near_NV_mass=[float(p[((xyz-v)**2).sum(-1)<=4**2].sum()) for v in g.POINTS],void_nm3=float((body&~solid).sum())*h**3)

def main():
    assert abs(recoil(200)-43.73)<.1
    cases=[(0.,0.),(12.,0.),(24.,0.),(24.,2.)]; diff=[diffusion(h,d,s) for h in (4.,2.,1.) for d,s in cases]
    checks=[]
    for d,s in [(0.,0.),(24.,0.),(24.,2.)]:
        _,p=g.diffuse(4,d,s,step_factor=.003); ref=g.reference(4,d,s); err=float((p-ref).abs().sum()); assert err<.002;checks.append(err)
    a=g.dipolar_matrix(g.AX[0].expand(4,3));b=g.dipolar_matrix(g.AX[[0,1,0,1]])
    assert abs(float(a[0,1])+2*52.07/7.5**3)<1e-12 and abs(float(a[0,2]))<1e-12
    ep,_=fem.solve(4,24,0);assert np.max(abs(ep))==0
    rows=[]
    for h in (4.,2.):
        for d in (0.,24.):
            e,meta=fem.solve(h,d); row=dict(depth_nm=d,mechanics=meta,strain=e.tolist());rows.append(row)
            if h!=2:continue
            row['pairs']=[dict(pair=i//2,mixed_axes=m,**spin.pair(e[i:i+2],m,g.POINTS[i:i+2].numpy())) for i in (0,2) for m in (False,True)]
            known=T.stack([spin.strain_hamiltonian(e[0],i) for i in range(4)]);B=np.array([1.3,2.1,3.2]);lines=odmr.lines(B,2.,known);p,sv,res=odmr.fit(lines,known);assert np.max(abs(p-np.r_[B,2.]))<1e-6
            assert np.max(abs(odmr.lines(-B,2.,known)-lines))<1e-8
            row['sensor']=dict(known_strain_site_index=0,frequencies_MHz=lines.tolist(),local_fit=p.tolist(),jacobian_singular_values=sv.tolist(),residual_MHz=res)
    print(json.dumps(dict(status='MODEL ONLY; illustrative 3D voxel solid, conditional vacancy source and formed pairs; not calibrated fabrication or sensor performance',torch=str(T.__version__),crystal_frame=['100','010','001'],bounds_nm=g.BOUNDS,points_nm=g.POINTS.tolist(),published_nominals=dict(branch_radius_nm=g.R,notch_width_nm=g.WIDTH,intrapair_nm=7.5,interpair_translation_nm=20),hypotheses=dict(branch_offset_nm=g.BRANCH_OFFSET,merge_depth_nm=g.MERGE_DEPTH,notch_length_nm=g.LENGTH,notch_depths_nm=[12,24],source='conditional Gaussian + slab, see c7_geometry.py',Dt_nm2=64.,traction_GPa=.1),unknown=dict(etch_kinetics=None,beam_transport=None,capture_rates=None,formation_yield=None,residual_strain=None,surface_noise=None),recoil_eV=recoil(200),diffusion=diff,diffusion_torch_scipy_L1=checks,parallel_J_kHz=(a*1000).tolist(),mixed_J_kHz=(b*1000).tolist(),mechanics_quantum_sensor=rows),indent=2))
if __name__=='__main__':main()
