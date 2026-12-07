import numpy as np,json
from pathlib import Path
exec(Path(__file__).with_name('genesis_r8.py').read_text().split('rows=[]')[0])
# Exact ideal-syndrome block decoder; independent blocks, no noisy ancilla circuit.
rows=[]
for T in (10000,100000):
 for c in (.0001,.01):
  for k in (1,2,5,10,20):
   a=joint(block(T,c,k,1)); d=a.argmax(1); p=np.zeros(4)
   for s0 in range(16):
    for j in range(4):p[j^d[s0]]+=a[s0,j]
   o=np.array([.9999,.0001/3,.0001/3,.0001/3]);p=conv(p,o)
   assert abs(p.sum()-1)<1e-9 and p.min()>=-1e-9
   rows.append(dict(T2_us=T,pair=c,interval=k,success={str(n):float(power(p,n//k)[0]) for n in (100,1000,10000)},elapsed_us=10000*(15.5+8/k)))
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2))
for T in (10000,100000):
 for c in (.0001,.01):print(max((r for r in rows if r['T2_us']==T and r['pair']==c),key=lambda r:r['success']['10000']))
