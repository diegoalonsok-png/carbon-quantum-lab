"""GENESIS R49: exact independent-shot majority probability; MODEL ONLY."""
from scipy.stats import binom
for p in [0.60,0.70474968,0.75,0.83151049,0.90,0.95]:
    n=1
    while binom.sf(n//2,n,p)<0.999:
        n+=2
    print(p,n,binom.sf(n//2,n,p))
