import json
from pathlib import Path
from lindblad import run
p=Path(__file__).parent
row=next(r for r in json.loads((p/'coherent_input.json').read_text())['rows'] if r['material']=='PL6' and r['sign']==1)
out=[]
for label,rates in [('baseline',(146,4.62,13,1000)),('electron_100us',(146,100,13,1000)),('electron_ideal',(146,float('inf'),13,1000)),('both_nuclei_ideal',(146,100,float('inf'),float('inf'))),('relaxation_only',(146,float('inf'),float('inf'),float('inf')))]:
 r=run(row,32,rates_override=rates); r['scenario']=label; r['rates_us']=[x if x!=float('inf') else None for x in rates]; out.append(r); print(json.dumps(r),flush=True)
(p/'sensitivity.json').write_text(json.dumps(out,indent=2))