"""CQ-ES02: ideal dual-gate field balance, not a quantum-device simulation.
Voltages V, dielectric thickness nm, fields V/nm. Channel at 0 V.
No self-consistent charge, quantum capacitance, screening, breakdown or bandgap.
"""
import json, torch

def run():
    torch.set_num_threads(1)
    dtype=torch.float64
    tol=torch.tensor([-.05,0,.05],dtype=dtype)
    perturb=torch.cartesian_prod(tol,tol)
    target=.15
    results=[]
    for top,bottom in [(10,10),(10,15),(10,20),(15,20),(20,20)]:
        nominal=torch.tensor([top,bottom],dtype=dtype)
        thickness=nominal*(1+perturb)
        def evaluate(v):
            fields=v/thickness
            mean=fields.mean(dim=1)
            imbalance=fields[:,0]-fields[:,1]
            return ((mean-target)**2+imbalance**2).mean(), mean, imbalance
        baseline=torch.tensor([3.,3.],dtype=dtype)
        start=evaluate(baseline)
        v=torch.nn.Parameter(baseline.clone())
        opt=torch.optim.Adam([v],lr=.03)
        for _ in range(500):
            opt.zero_grad();loss,*_=evaluate(v);loss.backward();opt.step()
            with torch.no_grad():v.clamp_(0,3)
        with torch.no_grad():
            end=evaluate(v)
            a=1/thickness[:,0];b=1/thickness[:,1]
            X=torch.cat([torch.stack([a/2,b/2],1),torch.stack([a,-b],1)],0)
            y=torch.cat([torch.full_like(a,target),torch.zeros_like(a)])
            exact=torch.linalg.lstsq(X,y).solution
            assert torch.all(exact>=0) and torch.all(exact<=3)
            assert torch.max(torch.abs(v-exact))<1e-5
            assert end[0]<=start[0]+1e-12
            results.append({'thickness_nm':[top,bottom],'gate_v':[float(v[0]),-float(v[1])], 'baseline_worst_imbalance_v_nm':float(start[2].abs().max()),'optimized_worst_imbalance_v_nm':float(end[2].abs().max()),'optimized_mean_field_range_v_nm':[float(end[1].min()),float(end[1].max())],'baseline_loss':float(start[0]),'optimized_loss':float(end[0])})
    return {'model':'ideal dual gate, equal permittivity, fixed channel potential; not a quantum simulation','torch':torch.__version__,'target_field_v_nm':target,'thickness_tolerance':.05,'scenarios_per_design':9,'validation':'gradient optimizer vs analytic least squares; 5/5 agree within 1e-5 V','results':results}
if __name__=='__main__':print(json.dumps(run(),indent=2))
