"""C7 conditional screening; no atomistic or experimental calibration."""
import torch as t, math, csv, json
from pathlib import Path
D=t.float64
t.set_num_threads(1)
out=Path(__file__).parent
T=t.tensor([300.,315.,340.],dtype=D)
r=t.tensor([7.,8.,12.,20.,30.,2000.],dtype=D)
J=52.04e6/r**3
rows=[]
for d,j in zip(r.tolist(),J.tolist()):
    for a in [1.,2.]:
        dt=1e6/(2*j*a)
        for tau in [80.,306.83,500.]:
            L=math.exp(-dt/tau)
            rows.append(dict(r_nm=d,angular_abs=a,J_Hz=j*a,CZ_us=dt,T2_us=tau,graph_state_fidelity=((1+L)/2)**2))
kB=8.617333262e-5
offsets=t.tensor([-.1,-.05,0.,.05,.1,.15],dtype=D)
p=t.sigmoid(offsets[None,:]/(kB*T[:,None]))
summary=dict(id='CQ-C7-SCREEN01',torch=str(t.__version__),temperature_K=T.tolist(),cases=len(rows),pair_rows=rows,charge_model=dict(offset_eV=offsets.tolist(),p_negative=p.tolist(),p_both_independent=(p*p).tolist()),thermal=dict(kBT_meV=(kB*T*1000).tolist(),hJ_over_kBT_300K=(4.135667696e-15*J/(kB*300)).tolist()),cell_density_cm3={str(d):1e21/d**3 for d in [8,12,20,30]},point_charge_energy_meV={str(d):1.439964/5.7/d*1000 for d in [8,12,20,30]},limitations='Conditional calculations only. Charge offsets not calibrated; optical pumping and charge kinetics omitted. Pair occupation is not entanglement probability. No singlet-triplet defect identified. No phononic bandgap, fabrication, gate fidelity, or measured yield. Ideal CZ and local control with pure dephasing only; no T1, pulse errors, leakage, or SPAM.')
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
with (out/'pair_sweep.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('torch',t.__version__,'cases',len(rows))
