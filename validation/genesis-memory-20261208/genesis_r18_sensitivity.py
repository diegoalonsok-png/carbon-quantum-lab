"""R18 sensitivity replay; same assumptions as genesis_r18_rf.py."""
import genesis_r18_rf as r, genesis_r16 as g, json,torch
v=[torch.atanh(torch.tensor(x['controls'],dtype=g.R)/g.maxamp).reshape(-1) for x in json.loads((r.P/'genesis_r16_robust.json').read_text())['gates']]
rows=[]
for mode in ('none','XY4','XY8'):
 for amp in (1,1.03):
  B=r.bloch(mode,amp)
  for det,scale in [(0,1),(.01,1)]:
   ks=[g.instrument(g.pulse(x,det,scale)[0].numpy(),pair) for x,pair in zip(v,g.pairs)]
   for q in (.005,.02,.05):
    for s in (5,10,25):
     for policy in ('hard','map'):
      f,m=r.run(B,ks,s,q,.005,policy);rows.append(dict(mode=mode,rf_amp=amp,mw_det_kHz=det*1000,q=q,spacing=s,policy=policy,F=f,mapping=m))
(r.P/'genesis_r18_readout_sensitivity.json').write_text(json.dumps(rows,indent=2)+'\n')
print('cases',len(rows))
