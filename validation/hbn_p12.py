"""P12: nuclear storage only, Gaussian OU dephasing, ideal XY8 filter, DFS.
All parameters illustrative, not measured in the proposed dimer. No SWAP or optical dynamics.
"""
import math, csv, itertools
from pathlib import Path
import torch as t
t.set_num_threads(1)
D=t.complex128
I=t.eye(2,dtype=D); X=t.tensor([[0,1],[1,0]],dtype=D); Y=t.tensor([[0,-1j],[1j,0]],dtype=D); Z=t.diag(t.tensor([1,-1],dtype=D)); P=[I,X,Y,Z]
# V for integral of unit variance stationary OU process, piecewise toggling y=+/-1.
def variance(T, spacing=None, tau=50.):
    pulses=[] if spacing is None else [(k+.5)*spacing for k in range(8*int(T//(8*spacing)))]
    a=v=last=0.; sign=1
    for end in pulses+[T]:
        d=end-last; m=-math.expm1(-d/tau)
        v+=2*tau*(d-tau*m)+2*sign*a*tau*m
        a=a*(1-m)+sign*tau*m; last=end;sign=-sign
    return max(v,0.),len(pulses)
def calculate(N, corr, dfs, dd, T1=1000., Tphi=1000., sigma=.06, tau=50., p_reset=1e-4, p_pulse=1e-4):
    # N resets at 1 us each, no extra hold. Pulses instantaneous, one block every 8 us.
    T=float(N); var,n=variance(T,1. if dd else None,tau)
    d=4 if dfs else 2; enc=t.eye(d,dtype=D)[:,[1,2]] if dfs else I
    bits=t.tensor([[int(x) for x in f'{k:0{2 if dfs else 1}b}'] for k in range(d)],dtype=t.float64)
    z=1-2*bits; diff=(z[:,None,:]-z[None,:,:])/2
    C=t.tensor([[1.,corr],[corr,1.]],dtype=t.float64) if dfs else t.ones((1,1),dtype=t.float64)
    decay=t.exp(-.5*sigma**2*var*t.einsum('abi,ij,abj->ab',diff,C,diff))
    # Markovian local thermal relaxation plus pure dephasing and independent reset Z errors.
    b=math.exp(-T/T1); l=math.exp(-T/(2*T1)-T/Tphi)*(1-2*p_reset)**N
    # Lumped isotropic pulse-error proxy, not dynamics of finite pulses.
    s=(1-4*p_pulse/3)**n; b*=s;l*=s
    w=[(1+b+2*l)/4,(1-b)/4,(1-b)/4,(1+b-2*l)/4]
    assert min(w)>=-1e-12
    ops=[(t.kron(a,c),wa*wc) for a,wa in zip(P,w) for c,wc in zip(P,w)] if dfs else list(zip(P,w))
    def channel(r):
        a=enc@r@enc.mH*decay
        return enc.mH@sum(p*u@a@u.mH for u,p in ops)@enc
    choi=t.zeros((4,4),dtype=D)
    for i,j in itertools.product(range(2),repeat=2):
        e=t.zeros((2,2),dtype=D);e[i,j]=1;choi+=t.kron(e,channel(e))/2
    phi=I.flatten()/math.sqrt(2); fe=t.vdot(phi,choi@phi).real.item(); surv=t.trace(choi).real.item()
    assert t.linalg.eigvalsh(choi).min()>=-1e-10 and 0<=surv<=1+1e-10
    return dict(cycles=N,corr=corr,encoding='DFS' if dfs else 'bare',xy8=dd,pulses=n,Favg=(2*fe+surv)/3,Fe=fe,survival=surv)
def main():
    assert abs(variance(10)[0]-2*50*(10-50*(-math.expm1(-10/50))))<1e-10
    assert variance(80,1)[0]<variance(80)[0]
    # Perfect collective dephasing alone cannot harm DFS, while independent noise can.
    ideal=dict(T1=1e15,Tphi=1e15,p_reset=0,p_pulse=0)
    assert abs(calculate(100,1,True,False,**ideal)['Favg']-1)<1e-10
    assert calculate(100,0,True,False,**ideal)['Favg']<.9
    rows=[calculate(N,c,d,x) for N,c,d,x in itertools.product((1,10,100,1000,10000),(0,.9,1),(False,True),(False,True))]
    # ideal pulse sensitivity, not a second fitted model
    rows+= [dict(calculate(N,.9,d,True,p_pulse=0),encoding=('DFS' if d else 'bare')+' ideal pulses') for N,d in itertools.product((1,10,100,1000,10000),(False,True))]
    with Path(__file__).with_name('hbn_p12_results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for r in rows:
        if r['corr']==.9: print(r)
    print('Torch',t.__version__,'70 scenarios; 4 explicit checks plus Choi positivity/survival checks')
if __name__=='__main__':main()
