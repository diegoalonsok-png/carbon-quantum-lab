"""P20: conditional encoded transfer with phase repetition, exact Pauli channels.
One logical qubit. 3 parallel physical paths assumed for pre-encoding. No physical interface.
Time in us. Logical codec errors, syndrome errors and correlated triple-Z are explicit proxies.
"""
import itertools, math, csv, json
from pathlib import Path
import torch as t
t.set_num_threads(1); D=t.float64; C=t.complex128
S=range(16); P=t.tensor([[[1,0],[0,1]],[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],dtype=C)
phi=t.tensor([1,0,0,1],dtype=C)/math.sqrt(2); bell=t.outer(phi,phi.conj())
# Error state: low 3 bits = physical Z pattern; bit 3 = parity of physical X.
comb=list(itertools.product(range(4),repeat=3)); ix=t.tensor(comb)
mask=t.tensor([sum((p in (2,3))<<(2-k) for k,p in enumerate(c))+8*(sum(p in (1,2) for p in c)%2) for c in comb])
xor=t.tensor([[a^b for b in S] for a in S]); v0=t.eye(16,dtype=D)[:,0]
def synd(z):return (((z>>2&1)^(z>>1&1))<<1)|((z>>1&1)^(z&1))
DEC={synd(z):z for z in (0,1,2,4)}
def pauli_idle(dt,t1=1e6,t2=1e6):
    a=math.exp(-dt/t2);b=math.exp(-dt/t1)
    return t.tensor([(1+b+2*a)/4,(1-b)/4,(1-b)/4,(1+b-2*a)/4],dtype=D)
def dep(f):
    e=1.5*(1-f);return t.tensor([1-e,e/3,e/3,e/3],dtype=D)
def link(f,bias):
    e=1.5*(1-f);return t.tensor([1-e,e*(1-bias)/2,e*(1-bias)/2,e*bias],dtype=D)
def conv(a,b):
    return t.stack([sum(a[j]*b[i^j] for j in range(4)) for i in range(4)])
def physical(w,common=0.):
    d=t.zeros(16,dtype=D);d.scatter_add_(0,mask,w[ix].prod(1));d=(1-common)*d+common*d[t.tensor([i^7 for i in S])];return d[xor]
def syndrome_matrix(s):
    Q=t.zeros((16,16),dtype=D)
    for e,m in itertools.product(S,range(4)):
        Q[e^DEC[synd(e&7)^m],e]+=s**m.bit_count()*(1-s)**(2-m.bit_count())
    assert t.allclose(Q.sum(0),t.ones(16,dtype=D),atol=1e-12,rtol=0)
    return Q
# Decode in X basis (inverse repetition encoder). Logical X parity = first physical Z bit;
# logical Z = parity of physical X. Do NOT ideal-correct a second time after noisy syndrome.
def decode(v):
    w=t.zeros(4,dtype=D)
    for e in S:w[((e>>2)&1) ^ (3*((e>>3)&1))]+=v[e]
    return w
def metrics(w):
    assert w.min()>-1e-12 and abs(w.sum()-1)<1e-12
    J=sum(p*(t.kron(P[0],u)@bell@t.kron(P[0],u).mH) for p,u in zip(w,P))
    assert t.linalg.eigvalsh(J).min()>-1e-12 and abs(t.trace(J).item()-1)<1e-12
    r=sum(a*b*(t.kron(u,v)@bell@t.kron(u,v).mH) for a,u in zip(w,P) for b,v in zip(w,P))
    neg=float((-t.linalg.eigvalsh(r.reshape(2,2,2,2).permute(0,3,2,1).reshape(4,4))).clamp(min=0).sum())
    return float((1+2*w[0])/3),float(t.vdot(phi,r@phi).real),neg

def evaluate(wall,f,bias,s,pcheck,common,lat=1.,codec_us=10.,check_us=5.,codec_f=.9995):
    w=link(f,bias); single=conv(w,t.tensor([1-common,0.,0.,common],dtype=D)); codec=dep(codec_f)
    bare=conv(conv(single,pauli_idle(wall-2*lat)),single)
    # Storage-only encoding after inbound link and before outbound link. 1 syndrome.
    # Include relaxation during codec+check overhead as if protected diamond, an optimistic proxy.
    after_hold=wall-2*lat-2*codec_us-check_us
    pre_hold=wall-2*lat-2*codec_us-3*check_us
    assert pre_hold>=0
    Q=syndrome_matrix(s); err=physical(dep(1-2*pcheck/3));
    check=Q@err@physical(pauli_idle(check_us))
    # codec time is charged, and its idle error is charged on the logical state.
    codec=conv(codec,pauli_idle(codec_us))
    a=decode(check@physical(pauli_idle(after_hold))@v0)
    after=conv(conv(conv(conv(single,codec),a),codec),single)
    L=physical(w,common)
    # 3 simultaneous paths; checkpoints after inbound, after storage, and after outbound.
    b=decode(check@L@check@physical(pauli_idle(pre_hold))@check@L@v0)
    pre=conv(conv(codec,b),codec)
    row=dict(wall_us=wall,F_access=f,Z_bias=bias,syndrome_bit_error=s,pcheck=pcheck,common_Z=common,lat_us=lat,codec_us=codec_us,check_us=check_us,F_codec=codec_f,hold_after_us=after_hold,hold_pre_us=pre_hold)
    for name,x in [('bare',bare),('encode_after',after),('encode_before',pre)]:
        a,b,c=metrics(x);row.update({name+'_Favg':a,name+'_Fbell':b,name+'_negativity':c})
    return row

def main():
    # Exact single-error correction, independent phase error polynomial and common-mode failure.
    p=.015; w=t.tensor([1-p,0.,0.,p],dtype=D);q=syndrome_matrix(0.)
    assert abs(float(decode(q@physical(w)@v0)[1])-(3*p*p-2*p**3))<1e-12
    assert abs(float(decode(q@physical(t.tensor([1.,0.,0.,0.],dtype=D),.01)@v0)[1])-.01)<1e-12
    assert abs(evaluate(44,1.,1.,0.,0.,0.,codec_f=1.)['encode_before_Favg']-1)<.0001
    rows=[evaluate(*a) for a in itertools.product((44.,110.,1100.,1e5),(.95,.99,.995), (1/3,.9,.99,1.),(0.,.001,.01),(0.,.0001), (0.,.001,.005))]
    dest=Path(__file__).parent
    with (dest/'hbn_p20_transfer_results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    chosen=[r for r in rows if r['wall_us'] in (44,1100) and r['syndrome_bit_error']==.001 and r['pcheck']==.0001 and r['F_access']==.99 and r['Z_bias'] in (1/3,.9,.99,1.) and r['common_Z'] in (0,.005)]
    (dest/'hbn_p20_transfer_results.json').write_text(json.dumps(dict(torch=t.__version__,count=len(rows),selected=chosen,checks='single-error polynomial, correlated triple-Z, trace and Choi positivity'),indent=2))
    print('Torch',t.__version__,'scenarios',len(rows))
    for r in chosen:print(r['wall_us'],r['Z_bias'],r['common_Z'],*[round(r[k+'_Favg']*100,6) for k in ('bare','encode_after','encode_before')])
if __name__=='__main__':main()
