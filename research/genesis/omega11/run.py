import json, math,itertools
from pathlib import Path
# Illustrative sensitivity sweep, not a fit to experimental data.
rows=[]
for r,beta,loss,recharge in itertools.product([1,1.5,2,2.5,3,4,5], [6,9,12], [1,100,10000], [1,100,10000]):
 k=1e9*math.exp(-beta*(r-2))
 cycle=1/loss+1/k+1/recharge
 rows.append(dict(r_nm=r,beta_nm_inv=beta,loss_Hz=loss,recharge_Hz=recharge,tunnel_Hz=k,ready_fraction=(1/loss)/cycle,neutral_fraction=(1/k)/cycle,donor_depleted_fraction=(1/recharge)/cycle,dipolar_scale_MHz=52.04/r**3))
assert all(abs(x['ready_fraction']+x['neutral_fraction']+x['donor_depleted_fraction']-1)<1e-12 for x in rows)
out=dict(assumptions='illustrative sequential renewal; no ionization during donor recharge; dipolar scale not decoherence; no fit',rows=rows)
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(len(rows))
