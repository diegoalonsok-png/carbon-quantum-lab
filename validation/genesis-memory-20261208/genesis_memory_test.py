import torch, itertools
D=torch.float64
# Pauli states: x mask, z mask. Phase repetition code |+++>, |--->.
# Logical X = any odd number of physical X; logical Z = majority Z after ideal decoding.
S=list(itertools.product(range(8),repeat=2)); idx={s:i for i,s in enumerate(S)}
def synd(z): return ((z&1)^((z>>1)&1)) + 2*(((z>>1)&1)^((z>>2)&1))
cor={0:0,1:1,3:2,2:4}
def chan(px,pz,pc=0):
    P=torch.zeros((64,64),dtype=D)
    for j,(x,z) in enumerate(S):
        for a,b in S:
            w=px**a.bit_count()*(1-px)**(3-a.bit_count())*pz**b.bit_count()*(1-pz)**(3-b.bit_count())
            P[idx[x^a,z^b],j]+=w*(1-pc)
            P[idx[x^a,z^b^7],j]+=w*pc
    return P
def measure(m,q):
    return torch.diag(torch.tensor([q**(m^synd(z)).bit_count()*(1-q)**(2-(m^synd(z)).bit_count()) for x,z in S],dtype=D))
def corr(m):
    P=torch.zeros((64,64),dtype=D)
    for j,(x,z) in enumerate(S): P[idx[x,z^cor[m]],j]=1
    return P
def cycle(pz,px,q,rz,rx,pc,rounds):
    idle=chan(px,pz); reset=chan(rx,rz,pc); ms=[measure(m,q) for m in range(4)]; cs=[corr(m) for m in range(4)]
    if rounds==1: return sum(cs[m]@reset@ms[m]@idle for m in range(4))
    if rounds==2: return sum(cs[a if a==b else 0]@reset@ms[b]@reset@ms[a]@idle for a,b in itertools.product(range(4),repeat=2))
    raise ValueError(rounds)
def run(pz=.02,px=.0001,q=.005,rz=.00025,rx=.00005,pc=.0001,rounds=1):
    A=cycle(pz,px,q,rz,rx,pc,rounds); assert torch.allclose(A.sum(0),torch.ones(64,dtype=D),atol=1e-12)
    v=torch.zeros(64,dtype=D); v[0]=1
    # Final ideal decoder used only to score stored logical information, not a physical operation.
    good=torch.tensor([x.bit_count()%2==0 and (z^cor[synd(z)])==0 for x,z in S],dtype=D)
    out={0:1.}
    for n in range(1,51):
        v=A@v; out[n]=float(good@v)
    return out
def bare(pz,px,n): return (1+(1-2*pz)**n)*(1+(1-2*px)**n)/4
if __name__=='__main__':
    runs=[run(rounds=1),run(rounds=2),run(pz=.006,rounds=1),run(pz=.006,rounds=2)]
    for n in (0,1,10,20,30,40,50): print(n,*(round(100*x,4) for x in [bare(.02,.0001,n),bare(.006,.0001,n),*[r[n] for r in runs]]))
    print('sweep reset common Z:')
    for pc in (0,.0001,.0005,.001,.002,.005,.01): print(pc,run(pz=.006,pc=pc,rounds=1)[50],run(pz=.006,pc=pc,rounds=2)[50])
    print('sweep readout:')
    for q in (.001,.005,.01,.02,.05,.1): print(q,run(pz=.006,q=q,rounds=1)[50],run(pz=.006,q=q,rounds=2)[50])
    assert abs(run(pz=0,px=0,q=0,rz=0,rx=0,pc=0)[50]-1)<1e-12
