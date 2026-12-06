import json,numpy as np
from phase_opt import Z,V,models,setup_phase_fixed,propagate_lab
from pathlib import Path
r=json.loads(Path('results.json').read_text()); out=[]
for name in models:
    row=max((x for x in r['rows'] if x['material']==name),key=lambda x:x['local_Z']); e,M,_=setup_phase_fixed(models[name]); T=row['T_us']; U=propagate_lab(e,M,row['B1_mT'],row['carrier_MHz'],T,row['shape'],row['dt_us']/2); K=(np.exp(2j*np.pi*(e-e.mean())*T)[:,None]*U)[4:,4:]; K=np.exp(-.5j*Z@np.array(row['phases_rad']))[:,None]*K; s=np.sum(abs(K)**2); f=(abs(np.trace(V.conj().T@K))**2+s)/72; out.append(dict(material=name,refined_dt_us=row['dt_us']/2,Favg=float(f),delta=float(abs(f-row['local_Z'])),leakage=float(1-s/8))); print(out[-1],flush=True)
Path('validation.json').write_text(json.dumps(out,indent=2))