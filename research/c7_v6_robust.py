import torch, math, json
from pathlib import Path
torch.manual_seed(42); torch.set_num_threads(2)
N=20000
z=torch.randn(N,64,3,dtype=torch.float64); u=torch.rand(N,64,dtype=torch.float64); v=torch.rand(N,1,dtype=torch.float64)
rows=[]
for sigma in [4.4,2.5,1.,.5]:
 for d in [7.2,8.,8.5]:
  r=z*sigma; r=r.clone();r[:,:,0]+=d; dist=r.norm(dim=-1); J=104000/dist.clamp_min(.3).pow(3)
  accept=(J>=150)&(J<=400)
  for n in [16,32,64]:
   for damage in [0.,.15]:
    p0=1-(1-.834)**.25; p=1-math.prod(1-p0*(1-damage)**i for i in range(4))
    good=(accept & (u<p))[:,:n]; count=good.sum(1)
    h=4 if n==16 else 8; w=n//h; g=good.reshape(N,h,w); reach=g & (g.reshape(N,-1).cumsum(1).reshape_as(g)==1); reach=reach & g
    for _ in range(n):
     nxt=reach.clone(); nxt[:,1:]|=reach[:,:-1]; nxt[:,:-1]|=reach[:,1:]; nxt[:,:,1:]|=reach[:,:,:-1]; nxt[:,:,:-1]|=reach[:,:,1:]; nxt &=g
     if torch.equal(nxt,reach):break
     reach=nxt
    rows.append(dict(sigma=sigma,d=d,n=n,damage=damage,window=float(accept.double().mean()),formation=p,mean=float(count.double().mean()),p4=float((count>=4).double().mean()),p12=float((count>=12).double().mean()),first_component4=float((reach.sum((1,2))>=4).double().mean())))
result={'torch':torch.__version__,'seed':42,'trials':N,'rows':rows,'budget':math.prod([.982,.97,.98,.97,.99]),'budget_low_charge':math.prod([.982,.92,.98,.97,.99])}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2))
