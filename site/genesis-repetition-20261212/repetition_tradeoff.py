"""GENESIS EN fixed-budget sensitivity, not measured device physics.
Each cycle has an assumed independent risk q of a persistent job-fatal event.
This intentionally pessimistic toy model is distinct from spin flips during
repeated interrogation of one stored state. No measured q is asserted.
"""
import math, json
from sequential_limit import K, LOGK

def fixed_failures(max_n=50, threshold=.9999):
    rows=[]
    lf=[math.lgamma(n+1) for n in range(max_n+1)]
    for n in range(1,max_n+1):
        failure=[0.0]*4
        for a in range(n+1):
            for b in range(n-a+1):
                for c in range(n-a-b+1):
                    counts=(a,b,c,n-a-b-c)
                    ll=[sum(k*x for k,x in zip(counts,r)) for r in LOGK]
                    h=max(range(4),key=ll.__getitem__)
                    posterior=1/sum(math.exp(x-ll[h]) for x in ll)
                    lm=lf[n]-sum(lf[x] for x in counts)
                    for j in range(4):
                        if j!=h or posterior<threshold:
                            failure[j]+=math.exp(lm+ll[j])
        rows.append(dict(n=n,per_class_failure=failure,worst=max(failure)))
    return rows

def risk_adjusted(row,q):
    n=row["n"]
    ls=n*math.log1p(-q)
    return -math.expm1(ls)+math.exp(ls)*row["worst"]

def main():
    rows=fixed_failures()
    assert abs(rows[15]["worst"]-9.190038056107882e-5)<1e-12
    assert abs(rows[29]["worst"]-2.396340900308724e-9)<1e-12
    scenarios=[]
    for q in (0,1e-7,1e-6,1e-5,1e-4):
        values=[dict(n=r["n"],failure=risk_adjusted(r,q)) for r in rows]
        best=min(values,key=lambda r:r["failure"])
        scenarios.append(dict(q=q,best_on_grid=best,at16=values[15],at30=values[29]))
    assert [x["best_on_grid"]["n"] for x in scenarios[1:]]==[25,21,19,15]
    print(json.dumps(dict(scope="Synthetic K; fixed n; assumed persistent failure hazard, not decoherence measurement",rows=rows,scenarios=scenarios),indent=2))
if __name__=="__main__":main()
