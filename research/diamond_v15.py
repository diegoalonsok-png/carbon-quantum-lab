"""CQ-DIAMOND02: all-diamond channel feasibility bounds, not predictions."""
import math, json, csv, pathlib, itertools
import torch
D=torch.float64
torch.set_num_threads(1)

def run():
    # Fixed-current comparison; all geometry and coherence priors are scenarios.
    I=14.1e-9; Vmax=.01; L=10e-6; h=100e-9; gamma=2*math.pi*28.024e9
    C=.1; photons=8.3; dead=10e-6; eps=5.7*8.8541878128e-12
    def field(w,d,n):
        x=((torch.arange(n,dtype=D)+.5)/n-.5)*w
        z=d+(torch.arange(n,dtype=D)+.5)/n*h
        r2=x[:,None]**2+z[None,:]**2
        return float(1e-7*I*(L*z[None,:]/(r2*torch.sqrt((L/2)**2+r2))).mean())
    def eta(T2):
        # exact optimum of exponential coherence envelope with dead time
        tau=(T2-2*dead+math.sqrt((2*dead-T2)**2+16*T2*dead))/4
        return math.sqrt(tau+dead)*math.exp(tau/T2)/(gamma*(2/math.pi)*tau*C*math.sqrt(photons))
    def required(target):
        lo,hi=1e-9,1.
        for _ in range(70):
            mid=(lo+hi)/2
            if eta(mid)>target: lo=mid
            else: hi=mid
        return hi
    for T2 in [20e-6,150e-6,186e-6]:
        t=torch.logspace(math.log10(T2/100),math.log10(3*T2),4096,dtype=D)
        e=torch.sqrt(t+dead)*torch.exp(t/T2)/(gamma*(2/math.pi)*t*C*math.sqrt(photons))
        assert abs(float(e.min())/eta(T2)-1)<1e-6
    rows=[]; err=0.
    for w_um,d_nm,rc in itertools.product([.2,.5,1.],[10,20,30,50,100],[0,100000,300000]):
        w=w_um*1e-6;d=d_nm*1e-9;B=field(w,d,512);err=max(err,abs(B-field(w,d,256))/B)
        Baxis=B/math.sqrt(3); target=min(20e-9,Baxis/5)
        need=required(target);rho_max=max(0,(Vmax/I-rc)*w*h/L)*100
        for T,bare in [(0.3,186),(77,150),(300,100)]:
            budget=1/need-1/(bare*1e-6)
            rows.append(dict(T_K=T,width_um=w_um,separation_nm=d_nm,total_contact_ohm=rc,max_rho_ohm_cm=rho_max,field_nT=B*1e9,projected_field_nT=Baxis*1e9,required_T2_us=need*1e6,assumed_bare_T2_us=bare,extra_dephasing_budget_s_inv=budget,possible_in_assumed_bare_limit=budget>=0,eta_target_nT_sqrtHz=target*1e9))
    assert err<1e-4 and len(rows)==135
    gates=[dict(diamond_nm=d,ideal_capacitance_fF_per_um2=eps/(d*1e-9)*1e3,ideal_field_V_nm=3/d) for d in [10,20,30,50,100]]
    ref=[r for r in rows if r['width_um']==.5 and r['separation_nm']==20 and r['total_contact_ohm']==100000]
    return dict(id='CQ-DIAMOND02',torch=str(torch.__version__),cases=len(rows),grid_relative_delta=err,reference=ref,gate_scenarios=gates,rows=rows,limitations='Fixed 14.1 nA sinusoidal amplitude, 10 mV maximum, normal ohmic channel, 10 um long and 100 nm thick, uniform current, no return path. Cubic NV axis projection 1/sqrt(3). Ideal AC echo, 8.3 detected photons, 10% contrast, 10 us dead time; require SNR 5 in 1 s and eta <=20 nT/sqrtHz. Bare T2 priors are not measured. Extra rate budget is an allowable rate, not actual noise. Parallel plate diamond gate ignores depletion, screening, breakdown and charge stability. No geometry or fabrication approval.')
if __name__=='__main__':
    out=run(); p=pathlib.Path(__file__).parent; (p/'cq-diamond02.json').write_text(json.dumps(out,indent=2)+'\n')
    with (p/'cq-diamond02.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out['rows'][0]);w.writeheader();w.writerows(out['rows'])
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2))
