"""Conditional audit of author supplied 32-cell CSV; not device validation."""
import torch as t, csv, json, pathlib
p=pathlib.Path(__file__).parent
with (p/'original'/'C7v2-32celdas-Pareja78.csv').open() as f: rows=list(csv.DictReader(f))
tau=t.tensor([float(r['T2_us']) for r in rows],dtype=t.float64)
dt=t.tensor([float(r['t_CZ_us']) for r in rows],dtype=t.float64)
conditional=t.exp(-dt/tau)*.98
out=[]
for joint in [.92,.95,.97,.99,.999,1.]:
    effective=joint*conditional
    out.append(dict(joint_NVminus=joint,per_NV_if_independent=joint**.5,mean_score=float(effective.mean()),pass90=int((effective>.9).sum()),pass95=int((effective>.95).sum()),pass99=int((effective>.99).sum())))
F=((1+t.exp(-dt/tau))/2)**2
centers=t.cartesian_prod(t.arange(4,dtype=t.float64),t.arange(4,dtype=t.float64),t.arange(2,dtype=t.float64))*20
pos=(centers[:,None,:]+t.tensor([[0.,0.,-3.75],[0.,0.,3.75]],dtype=t.float64)).reshape(-1,3)
delta=pos[:,None,:]-pos[None,:,:]; r=t.linalg.vector_norm(delta,dim=-1); mask=r>0; safe=t.where(mask,r,t.ones_like(r)); J=t.where(mask,52.04e6*(1-3*(delta[:,:,2]/safe)**2)/safe**3,0.)
cell=t.arange(32).repeat_interleave(2); inter=cell[:,None]!=cell[None,:]
within=abs(float(J[0,1])); cross=float(J[inter].abs().max()); sums=(J.abs()*inter).sum(dim=1)
result=dict(id='CQ-C7V2-AUDIT01',torch=str(t.__version__),n=len(rows),charge_sweep=out,conditional_proxy_mean=float(conditional.mean()),graph_state_fidelity_mean=float(F.mean()),graph_state_fidelity_min=float(F.min()),geometry=dict(cell_pitch_nm=20,pair_spacing_nm=7.5,axial_J_Hz=within,max_intercell_J_Hz=cross,max_intercell_to_intrapair=cross/within,max_sum_abs_intercell_Hz=float(sums.max())),limitations='Original 0.98 factor and joint charge probabilities are assumptions. Rounded CSV inputs. Graph state fidelity is not gate fidelity. Geometry assumes identical axial pairs, no positional uncertainty or control pulses. No boron confinement, phonon suppression, yield or hardware validation.')
(p/'audit.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
