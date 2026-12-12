"""Synthetic Poisson sequential readout benchmark; not measured NV data."""
import math, random, json
def poisson(rng,mu):
    p=1.; k=0
    while p>math.exp(-mu):
        p*=rng.random(); k+=1
    return k-1
def benchmark(shots=20000,seed=42,mu0=.4,mu1=.1,alpha=.00005,max_bins=100):
    rng=random.Random(seed)
    threshold=math.log((1-alpha)/alpha)
    errors=accepted=total=0
    for _ in range(shots):
        truth=rng.randrange(2); llr=0.; decision=None
        for t in range(1,max_bins+1):
            n=poisson(rng,mu0 if truth==0 else mu1)
            llr+=n*math.log(mu0/mu1)-(mu0-mu1)
            if abs(llr)>=threshold:
                decision=int(llr<0); break
        total+=t
        if decision is not None:
            accepted+=1; errors+=decision!=truth
    return dict(synthetic=True,shots=shots,accepted=accepted,rejected=shots-accepted,errors=errors,conditional_error=errors/accepted if accepted else None,mean_bins=total/shots,assumed_bin_us=1,mu0=mu0,mu1=mu1,alpha=alpha)
if __name__=="__main__":
    print(json.dumps(benchmark(),indent=2))
