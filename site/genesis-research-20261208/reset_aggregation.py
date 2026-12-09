"""Exact Markov-binomial error count for reset-separated circuit executions.
MODEL ONLY. A fixed binary target and stationary error process are assumed.
Neither gate fidelity nor Born probabilities are single-shot correctness.
"""
import math, json

def error(n,e,rho):
    assert n%2==1 and 0<=e<=1 and 0<=rho<=1
    a=[[0.,0.] for _ in range(n+1)]
    a[0][0]=1-e; a[1][1]=e
    for i in range(1,n):
        b=[[0.,0.] for _ in range(n+1)]
        for k in range(i+1):
            for s in (0,1):
                p=e*(1-rho)+rho*s
                b[k][0]+=a[k][s]*(1-p)
                b[k+1][1]+=a[k][s]*p
        a=b
    assert abs(sum(map(sum,a))-1)<1e-12
    return sum(map(sum,a[n//2+1:]))

def main():
    rows=[]
    for rho in (0,.01,.05,.1,.2,.3,.5):
        e=error(33,.05,rho)
        rows.append(dict(rho=rho,one_register_error=e,any50_error=-math.expm1(50*math.log1p(-e))))
    assert math.isclose(rows[0]['one_register_error'],sum(math.comb(33,k)*.05**k*.95**(33-k) for k in range(17,34)),rel_tol=1e-12)
    assert abs(error(33,.05,1)-.05)<1e-12
    return dict(status="MODEL ONLY / TRL 2",assumed_single_execution_error=.05,repetitions=33,rows=rows,partial_cycle_ms=25.527,partial_batch_ms=33*25.527,common_failure_ceiling=1e-6,notes="50 independent module error processes, except separately budgeted common failures. Full reset, RF, acceptance and processing latency not measured.")
if __name__=="__main__": print(json.dumps(main(),indent=2))
