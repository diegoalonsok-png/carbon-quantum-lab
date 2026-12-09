"""Independent vectorized recurrence for reset-separated binary decisions.
MODEL ONLY. Even-shot ties are resolved by an independent fair coin.
Underflow is not zero physical error. No measured reset or gate fidelity.
"""
import math,json,platform
import numpy as np

def recurrence(n,e,rho):
    a=np.zeros((n+1,2)); a[0,0]=1-e; a[1,1]=e
    p0=e*(1-rho); p1=p0+rho
    for i in range(1,n):
        b=np.zeros_like(a)
        b[:i+1,0]=a[:i+1,0]*(1-p0)+a[:i+1,1]*(1-p1)
        b[1:i+2,1]=a[:i+1,0]*p0+a[:i+1,1]*p1
        a=b
    assert abs(a.sum()-1)<1e-12
    return float(a[n//2+1:].sum() + (0.5*a[n//2].sum() if n%2==0 else 0))

def main():
    rows=[]
    for n in (1,10,33,100,1000):
        for rho in (0,.1,.2,.5,1):
            p=recurrence(n,.05,rho)
            if rho==0:
                q=sum(math.comb(n,k)*.05**k*.95**(n-k) for k in range(n//2+1,n+1))+(0.5*math.comb(n,n//2)*.05**(n//2)*.95**(n//2) if n%2==0 else 0)
                assert math.isclose(p,q,rel_tol=1e-10,abs_tol=1e-300)
            if rho==1: assert math.isclose(p,.05,rel_tol=1e-12)
            rows.append(dict(shots=n,rho=rho,error=p if p>0 else None,any50=-math.expm1(50*math.log1p(-p)) if p>0 else None,partial_batch_ms=n*25.527,underflow=(p==0)))
    return dict(status='MODEL ONLY',python=platform.python_version(),numpy=np.__version__,rows=rows)
if __name__=='__main__': print(json.dumps(main(),indent=2))
