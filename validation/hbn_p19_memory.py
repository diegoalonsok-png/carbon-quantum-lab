"""P19-M: conditional diamond memory with modulo-2 syndrome tracking.
Exact independent Pauli error probabilities, torch float64, no physical QEC circuit.
One logical qubit, 3 data nuclei plus ancilla. All timings/noise parameters illustrative.
"""
import torch as t, math, itertools, csv, json
from pathlib import Path
t.set_num_threads(1); D=t.float64
# state: lower 3 bits = physical Z mask; upper bit = parity of physical X mask
S=range(16)
def syndrome(z): return (((z>>2&1)^(z>>1&1))<<1)|((z>>1&1)^(z&1))
DEC={syndrome(z):z for z in (0,1,2,4)}
assert len(DEC)==4

def pauli(dt,t1,t2,pcheck=0.):
    assert 0<t2<=2*t1 and dt>=0
    a=math.exp(-dt/t2)*(1-4*pcheck/3); b=math.exp(-dt/t1)*(1-4*pcheck/3)
    w=t.tensor([(1+b+2*a)/4,(1-b)/4,(1-b)/4,(1+b-2*a)/4],dtype=D) # I,X,Y,Z
    assert w.min()>=-1e-12 and abs(w.sum()-1)<1e-12
    return w

comb=list(itertools.product(range(4),repeat=3)); ix=t.tensor(comb)
mask=t.tensor([sum((p in (2,3))<<k for k,p in enumerate(c)) + 8*(sum(p in (1,2) for p in c)%2) for c in comb])
# xor accumulation of Pauli labels; global phases do not affect Pauli channel
xor=t.tensor([[a^b for b in S] for a in S])

def transition(w,read=None):
    d=t.zeros(16,dtype=D);d.scatter_add_(0,mask,w[ix].prod(1)); M=d[xor]
    if read is not None:
        C=t.zeros((16,16),dtype=D)
        for old,m in itertools.product(S,range(4)):
            prob=read**m.bit_count()*(1-read)**(2-m.bit_count())
            C[old^DEC[syndrome(old&7)^m],old]+=prob
        M=C@M
    assert t.allclose(M.sum(0),t.ones(16,dtype=D),atol=1e-12,rtol=0)
    return M

def encoded(wall,t1,t2,cadence,pcheck,read,fa=.995,lat=1.,codec_f=.9995,codec_us=10.,check_us=50.):
    hold=wall-2*lat-2*codec_us
    if hold<0 or (cadence and cadence<check_us):return None
    n=int(hold//cadence) if cadence else 0;rem=hold-n*cadence
    v=t.eye(16,dtype=D)[:,0]
    if n:v=t.linalg.matrix_power(transition(pauli(cadence,t1,t2,pcheck),read),n)@v
    v=transition(pauli(rem,t1,t2))@v
    # ideal terminal recovery/decoder, costs included only in assumed codec_f, codec_us.
    pe=sum(v[i] for i in S if (i&7).bit_count()<=1 and i<8)
    scale=(2*fa-1)**2*(2*codec_f-1)**2
    f=.5+scale*(float(pe)*4-1)/6
    assert abs(v.sum()-1)<1e-8 and v.min()>-1e-10
    bare=.5+(2*math.exp(-(wall-2*lat)/t2)+math.exp(-(wall-2*lat)/t1))*(2*fa-1)**2/6
    return dict(wall_us=wall,T1_us=t1,T2_us=t2,cadence_us=cadence,checks=n,check_us=check_us,check_duty=n*check_us/wall,pcheck=pcheck,syndrome_bit_error=read,F_access=fa,F_codec=codec_f,Favg_encoded=f,Favg_bare=bare,improvement_pp=100*(f-bare))

def main():
    # Verify arbitrary input channel (Pauli Choi eigenvalues), ideal recovery, analytic phase-only round.
    p=.01;v=transition(t.tensor([1-p,0,0,p],dtype=D),0.)[:,0]
    assert abs(v[7]-(3*p*p-2*p**3))<1e-12
    v=transition(t.tensor([1.,0,0,0],dtype=D),0.)[:,0];assert v[0]==1
    assert abs(encoded(1100,1e20,1e20,100,0,0,1.,1.,1.)['Favg_encoded']-1)<1e-12
    rows=[]
    for wall,t1,c,p,s in itertools.product((44.,1100.,10000.,100000.,1000000.),(1e6,1e8),(0.,100.,1000.,10000.),(0.,1e-4,1e-3),(0.,.001,.01)):
        r=encoded(wall,t1,1e6,c,p,s)
        if r:rows.append(r)
    dest=Path(__file__).parent
    with (dest/'hbn_p19_memory_results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (dest/'hbn_p19_memory_results.json').write_text(json.dumps(dict(torch=t.__version__,rows=rows),indent=2))
    print('Torch',t.__version__,'cases',len(rows),'checks passed')
    for t1 in (1e6,1e8):
        for wall in (44.,1100.,10000.,100000.,1000000.):
            z=[r for r in rows if r['T1_us']==t1 and r['wall_us']==wall and r['pcheck']==.0001 and r['syndrome_bit_error']==.001]
            r=max(z,key=lambda r:r['Favg_encoded']);print('T1',t1,'wall',wall,'bare',r['Favg_bare'],'best',r['Favg_encoded'],'cadence',r['cadence_us'],'checks',r['checks'],'delta',r['improvement_pp'])
if __name__=='__main__':main()
