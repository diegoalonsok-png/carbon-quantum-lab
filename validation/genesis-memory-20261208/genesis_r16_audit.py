import genesis_r16 as g
import numpy as np, torch, json
from pathlib import Path
p=Path(__file__).parent; out=json.loads((p/'genesis_r16_results.json').read_text()); vs=[torch.atanh(torch.tensor(d['controls'],dtype=g.R)/g.maxamp).reshape(-1) for d in out['gates']]
rows=[]
for det,scale in [(0,1),(0.005,1),(0.01,1),(0.02,1),(0,1.01),(0,1.05),(0.01,1.01)]:
    gates=[]; fidelities=[]
    for v,pair in zip(vs,g.pairs):
        u,_=g.pulse(v,det,scale); u=u.numpy(); parity=g.bits[:,pair[0]]^g.bits[:,pair[1]]; target=np.stack([g.I.numpy() if b==0 else -1j*g.X.numpy() for b in parity]); fidelities.append(float(abs(np.vdot(target,u)/16)**2)); gates.append(g.instrument(u,pair))
    g.KS=gates; r=dict(detuning_kHz=det*1000,amplitude_scale=scale,gate_F=fidelities,cycle50_F=g.run(.005,.001,interval=148)[-1]['F']); rows.append(r); print(r)
g.KS=[g.instrument(g.pulse(v)[0].numpy(),pair) for v,pair in zip(vs,g.pairs)]
matched={'idle':g.run(0,0,idle=True,interval=148),'active':[]}
for q in (.001,.005,.05):
    for ns in (0,1,5,10,20,50,100): matched['active'].append(dict(q=q,dwell_ns=ns,rows=g.run(ns/1000,q,interval=148)))
print('matched idle',matched['idle'][-1]); print('matched active',[(r['q'],r['dwell_ns'],r['rows'][-1]['F']) for r in matched['active']]);
(p/'genesis_r16_audit.json').write_text(json.dumps(dict(robustness=rows,matched=matched),indent=2))
