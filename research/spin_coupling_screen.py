"""CQ-SPIN02: optimistic dipolar coupling and dephasing screen; not a gate design."""
import json, math, torch
D=torch.float64
def run():
    torch.set_num_threads(1)
    # Upper bound on electron point-dipole frequency coefficient, angular factor 2.
    h=6.62607015e-34; muB=9.2740100783e-24; ge=2.0023
    pref=1e-7*(ge*muB)**2/h
    rows=[]
    for r in (.01,.02,.05,.1,.2,.5,1.,2.,2.5):
        J=2*pref/(r*1e-6)**3
        # Conditional optimistic identification with effective ZZ coefficient:
        # H/h = J ZZ /4; not derived for actual NV spin-1 geometry.
        t=1/(2*J)
        for T2 in (100,186,500,1000):
            ratio=t/(T2*1e-6)
            # Independent Markovian pure dephasing on both ideal qubits.
            # Entanglement fidelity = ((1+exp(-t/T2))/2)^2.
            f=((1+math.exp(-ratio))/2)**2
            avg=(4*f+1)/5
            rows.append(dict(separation_um=r,assumed_T2_us=T2,
                dipolar_angular_bound_Hz=J,conditional_CZ_time_us=t*1e6,
                conditional_average_gate_fidelity=avg))
    vals=torch.tensor([r["conditional_average_gate_fidelity"] for r in rows],dtype=D).reshape(9,4)
    assert torch.all(vals[1:]<=vals[:-1]) and torch.all(vals[:,1:]>=vals[:,:-1])
    assert torch.all((vals>=.4)&(vals<=1))
    return dict(id="CQ-SPIN02",torch=str(torch.__version__),cases=len(rows),rows=rows,
        limitations="Point dipoles, optimistic angular factor and hypothetical effective ZZ identification, independent exponential dephasing only. T2 scenarios are assumptions, not measurements or bounds on actual gate fidelity. No leakage, control, spectral diffusion, charge stability, fabrication or physical QPU validation. Distances are exploratory not process specifications.")
if __name__=="__main__": print(json.dumps(run(),indent=2,allow_nan=False))
