"""R51: independent-shot majority bounds for 50 independent two-qubit tasks."""
from scipy.stats import binom
m=50
for p in [0.7047496841978739,0.75,0.831510494220156,0.90]:
    n=1
    while binom.sf(n//2,n,p)<1-0.001/m:
        n+=2
    q=float(binom.sf(n//2,n,p))
    print(dict(p=p,n=n,total_shots=m*n,global_independent=q**m,union_lower=1-m*(1-q),parallel_ms=n*0.535827,serial_ms=m*n*0.535827))
