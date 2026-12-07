import numpy as np
import json
from pathlib import Path
rows=[]
for a in range(2):
 for b in range(2):
  v=np.eye(16)[:,8*a+4*b]
  for gate in [lambda a,b,s,c:(a,b,s^a,c),lambda a,b,s,c:(a,b,s^b,c),lambda a,b,s,c:(a,b,s,c^(a&b))]:
   w=np.zeros(16)
   for i in range(16):
    out=gate(*[(i>>k)&1 for k in (3,2,1,0)])
    w[sum(x<<k for x,k in zip(out,(3,2,1,0)))]=v[i]
   v=w
  i=int(np.argmax(abs(v)**2))
  result=2*(i&1)+((i>>1)&1)
  assert result==a+b
  rows.append(dict(a=a,b=b,result=result))
print(json.dumps(rows,indent=2))
