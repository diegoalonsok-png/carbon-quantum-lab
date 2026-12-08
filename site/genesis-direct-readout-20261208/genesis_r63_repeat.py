"""GENESIS R63: repetition of deterministic readouts vs quantum phase.
MODEL ONLY. No gate fidelity is interpreted as classical success probability.
Python 3 + PyTorch. The 0.9938 classical success rate is illustrative.
"""
import math, json
import torch

def majority(p,n):
    assert n>0 and n%2==1
    k=torch.arange(n//2+1,n+1,dtype=torch.float64)
    c=torch.tensor([math.comb(n,int(i)) for i in k],dtype=torch.float64)
    return float((c*p**k*(1-p)**(n-k)).sum())

def main():
    p=.9938
    rows=[]
    for n in [1,3,5,7,9,33]:
        f=majority(p,n)
        rows.append(dict(repetitions=n,correct=f,all50_independent=f**50,
                         all50_with_common_failure_0_001=(1-.001)*f**50,
                         cycle_subtotal_ms=18.03*n))
    X=torch.tensor([[0,1],[1,0]],dtype=torch.complex128)
    phases=[]
    for phi in [0.,.2,math.pi]:
        v=torch.tensor([1,0,0,complex(math.cos(phi),math.sin(phi))],dtype=torch.complex128)/math.sqrt(2)
        phases.append(dict(phi=phi,Z_probabilities=v.abs().square().tolist(),XX=float(torch.vdot(v,torch.kron(X,X)@v).real)))
    assert abs(majority(.8,3)-.896)<1e-12
    assert abs(majority(.5,9)-.5)<1e-12
    assert rows[1]['correct']<.9999<rows[2]['correct']
    assert abs(phases[0]['XX']-1)<1e-12 and abs(phases[-1]['XX']+1)<1e-12
    assert all(abs(x-y)<1e-12 for x,y in zip(phases[0]['Z_probabilities'],phases[-1]['Z_probabilities']))
    return dict(status='MODEL ONLY',assumed_classical_p=p,rows=rows,phase_example=phases,
                standard_error_p_half=[dict(shots=n,SE=.5/math.sqrt(n)) for n in [100,1000,10000,1000000]],checks=5)
if __name__=='__main__':print(json.dumps(main(),indent=2))
