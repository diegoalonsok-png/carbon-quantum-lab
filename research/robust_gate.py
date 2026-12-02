"""CQ-ES03: deterministic robust search in PyTorch, verified by linear programming.
Ideal fixed-channel-potential model, not actual NV fields or hardware instructions.
"""
import itertools,json
import torch
import numpy as np
from scipy.optimize import linprog

torch.set_num_threads(1)
D=torch.float64
TARGET=.15; DV=.01; VMAX=3-DV

def model(t):
    z=torch.tensor(list(itertools.product([-.05,0,.05],[-.05,0,.05],[-DV,0,DV],[-DV,0,DV])),dtype=D)
    inv=1/(torch.tensor(t,dtype=D)*(1+z[:,:2])); offset=z[:,2:]*inv
    a=torch.cat((inv/2,inv*torch.tensor([1.,-1.],dtype=D)))
    c=torch.cat((offset.mean(1)-TARGET,offset[:,0]-offset[:,1]))
    def objective(v):return (v@a.T+c).abs().amax(dim=-1)
    return z,a,c,objective

def run():
    rows=[]
    for t in [(10,10),(10,15),(10,20),(15,20),(20,20)]:
        z,a,c,obj=model(t)
        nominal=(torch.tensor(t,dtype=D)*TARGET).clamp(max=VMAX)
        lo=torch.zeros(2,dtype=D);hi=torch.full((2,),VMAX,dtype=D)
        for _ in range(6):
            axes=[torch.linspace(lo[i],hi[i],81,dtype=D) for i in range(2)]
            grid=torch.cartesian_prod(*axes);scores=obj(grid);v=grid[scores.argmin()]
            step=(hi-lo)/80;lo=(v-2*step).clamp(0,VMAX);hi=(v+2*step).clamp(0,VMAX)
        mat=np.column_stack((a.numpy(),-np.ones(len(a))))
        lp=linprog([0,0,1],A_ub=np.vstack((mat,np.column_stack((-a.numpy(),-np.ones(len(a)))))),b_ub=np.r_[-c.numpy(),c.numpy()],bounds=[(0,VMAX),(0,VMAX),(0,None)],method='highs')
        assert lp.success
        baseline=float(obj(nominal));opt=float(obj(v));delta=opt-lp.fun
        assert opt<=baseline+1e-8 and abs(delta)<1e-7
        fields=(v+z[:,2:])/(torch.tensor(t,dtype=D)*(1+z[:,:2]))
        rows.append(dict(thickness_nm=t,nominal_v=nominal.tolist(),optimized_magnitudes_v=v.tolist(),nominal_worst_v_nm=baseline,optimized_worst_v_nm=opt,improvement_percent=100*(baseline-opt)/baseline,lp_delta_v_nm=delta,mean_field_min_v_nm=float(fields.mean(1).min()),mean_field_max_v_nm=float(fields.mean(1).max())))
    return dict(id='CQ-ES03',date='2026-12-02',torch=str(torch.__version__),scenarios_per_design=81,total_scenarios=405,objective='minimize maximum absolute mean-field deviation or inter-gate field imbalance',target_v_nm=TARGET,thickness_tolerance=.05,voltage_error_v=DV,nominal_voltage_cap_v=VMAX,rows=rows,limitations='Ideal fixed channel potential, independent bounded thickness and voltage errors. No charge screening, breakdown, gate-to-NV coupling, actual device performance or fabrication approval.')
if __name__=='__main__':print(json.dumps(run(),indent=2))
