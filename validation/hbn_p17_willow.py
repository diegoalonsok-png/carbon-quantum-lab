"""P17 benchmark using Willow's published 1.1 us QEC clock ONLY as wall-time yardstick.
Not a Google processor simulation. 40 clock periods are not 40 circuit layers.
F_access is end-to-end mean one-qubit fidelity per direction, including transfer error.
Latency values and memory T1 values assumed; storage occurs only outside access time.
"""
import csv, math, itertools
from pathlib import Path
from hbn_p17 import channel
CLOCK=1.1
cases=[('hBN',1000,162,.995,.1),('hBN_target',1000,1000,.995,.1)]+[(f'diamond_{f}',1e6,1e6,f,lat) for f,lat in itertools.product((.95,.99,.995,.999),(1.,5.,10.))]
rows=[]
for n,(name,t1,t2,f,lat),access in itertools.product((10,40,100,1000),cases,(1,5,10)):
    wall=n*CLOCK;hold=wall-2*access*lat
    if hold<0:continue
    fa,fb,neg=channel(t1,t2,hold,f,access)
    rows.append(dict(case=name,clock_periods=n,wall_us=wall,oneway_latency_us=lat,roundtrips=access,hold_us=hold,F_access=f,Favg=fa,Fbell=fb,negativity=neg))
p=Path(__file__).with_name('hbn_p17_willow.csv')
with p.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('rows',len(rows))
for r in rows:
    if r['roundtrips']==1 and (r['case']=='hBN' or r['case'] in ('diamond_0.95','diamond_0.99','diamond_0.995') and r['oneway_latency_us']==1): print(r['case'],r['wall_us'],round(r['Favg']*100,4),round(r['Fbell']*100,4))
