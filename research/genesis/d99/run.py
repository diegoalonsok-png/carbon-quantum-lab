import numpy as np,json
from pathlib import Path
# Effective circuit: GHZ preparation, memory roundtrip, inverse circuit, readout.
# Pauli Z errors after each preparation CNOT on its target, memory and retrieval.
rows=[]
for n in [2,4,8,16,32,64,100]:
 for p in [1e-5,1e-4,1e-3]:
  for T in [.1,1,10]:
   t=1e-4; read=.001
   coherence=(1-2*p)**(3*n-1)*np.exp(-n*t/T)
   fidelity=(1+coherence)/2
   # inverse GHZ maps phase parity onto first bit; independent readout flips
   success=(fidelity*(1-read)+(1-fidelity)*read)*(1-read)**(n-1)
   rows.append(dict(n=n,p=p,T=T,fidelity=fidelity,success=success))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2))
print(len(rows));print([r for r in rows if r['p']==1e-5 and r['T']==10])
