import numpy as np,json
from scipy.linalg import expm
rng=np.random.default_rng(20261207)
H=np.array([[1,1],[1,-1]])/np.sqrt(2)
CZ=np.diag([1,1,1,-1])
assert np.max(abs(expm(-1j*np.pi*np.diag([0,0,0,1]))-CZ))<1e-12
U=np.kron(np.eye(2),H)@CZ@np.kron(np.eye(2),H)
rows=[]
for a in range(2):
 for b in range(2):
  expected=2*a+(a^b)
  assert np.argmax(abs(U@np.eye(4)[:,2*a+b])**2)==expected
  for read in [0,.001,.01]:
   for flip in [0,.001,.01]:
    p=flip+read-2*flip*read
    probs=np.array([(1-p)**(2-(j^expected).bit_count())*p**((j^expected).bit_count()) for j in range(4)])
    assert abs(probs.sum()-1)<1e-12
    rows.append(dict(a=a,b=b,expected=expected,read_error=read,flip=flip,success=float(probs[expected]),counts=rng.multinomial(10000,probs).tolist()))
print(json.dumps(rows,indent=2))
