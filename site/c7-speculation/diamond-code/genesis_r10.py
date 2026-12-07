import numpy as np,json
from pathlib import Path
exec(Path(__file__).with_name('genesis_r8.py').read_text().split('rows=[]')[0])
N=512; idx=np.arange(64); syn=idx//4; bits=np.array([i.bit_count() for i in range(16)])
def channel(c):
 a=joint(block(10000,c,2,1)).ravel(); o=np.zeros(64);o[0]=.9999;o[1:4]=.0001/3;a=np.maximum(conv(a,o),0);return a/a.sum()
def transform(v):
 v=v.copy();h=1
 while h<64:
  z=v.reshape(-1,64//(2*h),2*h);x=z[:,:,:h].copy();y=z[:,:,h:].copy();z[:,:,:h]=x+y;z[:,:,h:]=x-y;h*=2
 return v
cs=[.0001,.01]; A=[channel(c) for c in cs]; F=np.array([fw(a) for a in A]); e=.01; like=e**bits*(1-e)**(4-bits); rng=np.random.default_rng(20261207)
state=np.zeros(N,int); regime=np.zeros(N,int); b=np.zeros((N,2,64));b[:,0,0]=1; fixed=b[:,0].copy(); rows=[]
for t in range(1,5001):
 regime^=(rng.random(N)<.02);state^=np.where(regime,rng.choice(64,N,p=A[1]),rng.choice(64,N,p=A[0]));obs=state//4^rng.choice(16,N,p=like); L=like[obs[:,None]^syn]
 fixed=np.maximum(transform(transform(fixed)*F[0])/64,0)*L;fixed/=fixed.sum(1)[:,None]
 b=.98*b+.02*b[:,::-1];b=np.maximum(transform(transform(b.reshape(-1,64))*np.tile(F,(N,1))).reshape(N,2,64)/64,0)*L[:,None,:];b/=b.sum((1,2))[:,None,None]
 if t*2 in (10,100,1000,10000):
  truth=state%4^std[state//4]; out={'cycles':t*2}
  for name,p in [('fixed',fixed),('adaptive',b.sum(1))]:
   logical=np.zeros((N,4))
   for s0 in range(16):
    for j in range(4):logical[:,j^std[s0]]+=p[:,4*s0+j]
   out[name]=float(np.mean(logical.argmax(1)==truth))
  rows.append(out);print(out,flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2))
