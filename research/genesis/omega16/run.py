import itertools,json,math
from pathlib import Path
rows=[]
for r,beta,loss,T2,swap in itertools.product([2,2.5,2.945476,3],[6,9,12],[1,100,10000],[.001,.01,.1],[.99,.999,.9999]):
 k=1e9*math.exp(-beta*(r-2)); t=.001
 p=math.exp(-loss*t); fbare=(1+p)/2
 coherence=math.exp(-t/T2)*k/(k+1/T2)
 fmem=(2+coherence)/3
 fprotected=.5+(fmem-.5)*swap**2
 rows.append(dict(r_nm=r,beta=beta,loss_Hz=loss,T2_s=T2,swap_contrast=swap,bare_F=fbare,conditional_protected_F=fprotected,mean_recovery_s=1/k))
out=dict(assumptions='Illustrative erasure-to-mixed channel, ideal advance storage, single detected loss, exponential nuclear dephasing, swap contrast not gate fidelity; conditional and unconditional metrics not directly comparable',rows=rows)
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(len(rows));print([x for x in rows if x['r_nm']==2.945476 and x['beta']==9 and x['loss_Hz']==100 and x['swap_contrast']==.9999])
