#!/usr/bin/env python3
"""Fixed-budget readout: exact finite-sample selective Bayes risk and drift sensitivity.
Not a GENESIS device prediction. Equal priors, reference binary channel .162/.504.
Requires scipy. Correlation model is a beta-binomial sensitivity scenario, not fitted.
"""
import json
import math
from scipy.stats import binom, betabinom
import numpy as np

def distributions(n, rho=0):
    k=np.arange(n+1)
    def pmf(p):
        if rho==0:return binom.pmf(k,n,p)
        t=1/rho-1
        return betabinom.pmf(k,n,p*t,(1-p)*t)
    return pmf(.162),pmf(.504)

def risk(n, rho=0, eps=1e-4):
    a,b=distributions(n,rho)
    mass=(a+b)/2
    err=np.minimum(a,b)/2
    posterior=err/mass
    keep=posterior<=eps
    coverage=float(mass[keep].sum())
    return dict(n=n,rho=rho,forced_error=float(err.sum()),min_posterior_error=float(posterior.min()),coverage=coverage,conditional_error=float(err[keep].sum()/coverage) if coverage else None)

def main():
    rows=[risk(n,rho) for rho in (0,.01,.05) for n in (7,10,20,50,96,147,300)]
    for r in rows:
        assert 0<=r['forced_error']<=.5 and 0<=r['coverage']<=1+1e-12
        assert r['conditional_error'] is None or r['conditional_error']<=1e-4+1e-12
    assert abs(risk(10)['forced_error']-.11459721782738)<1e-12
    print(json.dumps({'posterior_threshold':1e-4,'rows':rows},indent=2))
if __name__=='__main__':main()
