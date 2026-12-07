import numpy as np,json
from pathlib import Path
# Load only definitions from R8, avoiding its sweep.
exec(Path(__file__).with_name('genesis_r8.py').read_text().split('rows=[]')[0])
N=512; seed=20261207; rng=np.random.default_rng(seed)
idx=np.arange(64); xor=idx[:,None]^idx; syn=idx//4; log=idx%4
rows=[]
for e in (.001,.01):
 for c in (.0001,.001):
  k=2; a=joint(block(10000,c,k,1)).ravel(); a=np.maximum(a,0);a/=a.sum()
  overhead=np.zeros(64);overhead[0]=.9999;overhead[1:4]=.0001/3
  a=conv(a,overhead);a=np.maximum(a,0);a/=a.sum()
  train=joint(block(10000,.0001,k,1)).ravel();train=conv(train,overhead);train=np.maximum(train,0);train/=train.sum()
  # Bayesian filter in Pauli frame, exact 64 cosets; batched Walsh transform.
  def batchfw(v):
   v=v.copy();h=1
   while h<64:
    z=v.reshape(-1,64//(2*h),2*h);x=z[:,:,:h].copy();y=z[:,:,h:].copy();z[:,:,:h]=x+y;z[:,:,h:]=x-y;h*=2
   return v
  tf=fw(train); state=np.zeros(N,dtype=int); prev=np.zeros(N,dtype=int); hard=np.zeros(N,dtype=int); b=np.zeros((N,64));b[:,0]=1
  dec=train.reshape(16,4).argmax(1); masks=np.arange(16); bits=np.array([int(i).bit_count() for i in masks]); likelihood=e**bits*(1-e)**(4-bits)
  for t in range(1,501):
   state^=rng.choice(64,N,p=a); noise=rng.choice(16,N,p=likelihood); obs=state//4^noise
   hard^=dec[obs^prev];prev=obs
   b=batchfw(batchfw(b)*tf)/64;b=np.maximum(b,0);b*=likelihood[obs[:,None]^syn];b/=b.sum(1)[:,None]
   if t*k in (10,100,1000):
    # Same ideal terminal syndrome supplied to both decoders.
    actual=state//4; truth=state%4
    bh=b.reshape(N,16,4)[np.arange(N),actual].argmax(1)
    hh=hard^std[actual^prev]
    rows.append(dict(e=e,c=c,cycles=t*k,bayes=float(np.mean(bh==truth)),hard=float(np.mean(hh==truth)),n=N))
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(seed=seed,rows=rows),indent=2));print(json.dumps(rows))
