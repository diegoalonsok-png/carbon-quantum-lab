"""Finite RF pulse modulation in a single nuclear memory; illustrative OU + Markov noise.
Time us, cyclic frequency MHz, angular frequency rad/us. No transfer or optical dynamics.
"""
import torch as T, math, csv, json
from pathlib import Path
T.set_num_threads(1)
D=T.float64

def run(dt=.05, samples=256, seed=1301, total=160., configs=None):
    if configs is None:
        configs=[(0.,0.,'idle')]+[(s,w,k) for s in (1.,2.,5.,10.) for w in (.5,1.) if w<s for k in ('square','gaussian')]
    C=len(configs); N=round(total/dt); rng=T.Generator().manual_seed(seed)
    time=(T.arange(N,dtype=D)+.5)*dt
    control=T.zeros(N,C,2,dtype=D); counts=[]
    for i,(spacing,width,shape) in enumerate(configs):
        if not spacing: counts.append(0); continue
        n=8*int(total//(8*spacing)); counts.append(n)
        for p in range(n):
            center=(p+.5)*spacing; idx=(time>=center-width/2)&(time<center+width/2)
            g=T.ones_like(time[idx]) if shape=='square' else T.exp(-.5*((time[idx]-center)/(.2*width))**2)
            g*=math.pi/(g.sum()*dt); control[idx,i, [0,1,0,1,1,0,1,0][p%8]]=g
    z=T.randn(samples,generator=rng,dtype=D)*.06
    amp=1+.02*T.randn(samples,generator=rng,dtype=D)
    static=.02*T.randn(samples,generator=rng,dtype=D)
    ou=math.exp(-dt/50); innov=.06*math.sqrt(1-ou*ou)
    M=T.eye(3,dtype=D).expand(C,samples,3,3).clone()
    decay=T.tensor([math.exp(-dt*(1/2000+1/1000)/2)]*2+[math.exp(-dt/2000)],dtype=D).view(1,1,3,1)
    reset=T.tensor([.9998,.9998,1.],dtype=D).view(1,1,3,1)
    for k in range(N):
        # Stationary OU with shared noise realizations for paired comparison.
        z=ou*z+innov*T.randn(samples,generator=rng,dtype=D)
        w=T.cat((control[k,:,None,:]*amp[None,:,None],(z+static).view(1,samples,1).expand(C,-1,-1)),dim=-1)
        a=T.linalg.vector_norm(w,dim=-1,keepdim=True)*dt
        u=w/(T.linalg.vector_norm(w,dim=-1,keepdim=True).clamp_min(1e-30))
        M=M*decay
        M=M*a.cos()[...,None]+T.linalg.cross(u[...,None].expand_as(M),M,dim=-2)*a.sin()[...,None]+u[...,None]*(u[...,None]*M).sum(dim=-2,keepdim=True)*(1-a.cos()[...,None])
        M=M*decay
        if (k+1)%round(1/dt)==0:M=M*reset
    values=.5+M.diagonal(dim1=-2,dim2=-1).sum(-1)/6
    rows=[]
    for i,(s,w,shape) in enumerate(configs):
        rows.append(dict(spacing_us=s,width_us=w,shape=shape,pulses=counts[i],duty=counts[i]*w/total,peak_Rabi_MHz=float(control[:,i,:].abs().max()/(2*math.pi)),Favg=float(values[i].mean()),MC_SE=float(values[i].std(unbiased=True)/math.sqrt(samples))))
    return rows

if __name__=='__main__':
    rows=run(); best=max(rows,key=lambda r:r['Favg']); cfg=[(0.,0.,'idle'),(best['spacing_us'],best['width_us'],best['shape'])]
    verify=run(dt=.025,samples=512,seed=1302,configs=cfg)
    p=Path(__file__).parent
    with (p/'hbn_p13_results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    (p/'hbn_p13_results.json').write_text(json.dumps(dict(torch=T.__version__,rows=rows,independent_refined=verify),indent=2))
    for r in sorted(rows,key=lambda r:r['Favg'],reverse=True): print(r)
    print('independent refined',verify)
