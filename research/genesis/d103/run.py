import numpy as np,json
from pathlib import Path
# Exact classical phase-error Markov model of 3-spin repetition, noisy syndrome, immediate recovery.
z=np.arange(8); w=np.array([int(x).bit_count() for x in z]); syn=lambda x: ((x^(x>>1))&1)|(((x^(x>>1))&2))
lookup=[0,1,4,2]; rows=[]
for p in [.0001,.001]:
 for q in [0,.0001,.001,.01]:
  M=np.zeros((8,8))
  for x in z:
   for e in z:
    for m in range(4):
     y=int(x^e); k=m.bit_count(); out=y^lookup[syn(y)^m]
     M[x,out]+=p**w[e]*(1-p)**(3-w[e])*q**k*(1-q)**(2-k)
  assert np.max(abs(M.sum(1)-1))<1e-12
  for c in [100,1000,10000]:
   a=np.linalg.matrix_power(M,c)[0]; logical=float(a[w>=2].sum()); rows.append([p,q,c,logical,float((1-logical)**100)])
Path(__file__).with_name('results.json').write_text(json.dumps(rows));print(json.dumps(rows))
