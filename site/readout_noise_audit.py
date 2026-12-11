#!/usr/bin/env python3
"""Conditional engineering audit: ideal iid binary readout and detuning budget.
No device measurements; probabilities are literature inputs, not a full EN model.
Run: python readout_noise_audit.py > readout_noise_audit.json
"""
import json
import math

P0, P1 = .162, .504

def bayes_error(n, p0=P0, p1=P1):
    """Minimum equal-prior error after n iid Bernoulli observations."""
    if not (0 < p0 < p1 < 1 and n >= 0):
        raise ValueError('invalid Bernoulli model')
    return .5 * math.fsum(math.exp(math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1) + min(k*math.log(p0)+(n-k)*math.log1p(-p0),k*math.log(p1)+(n-k)*math.log1p(-p1))) for k in range(n+1))

def minimum_shots(target, modules=1):
    def error(n):
        return -math.expm1(modules*math.log1p(-bayes_error(n)))
    lo, hi = 0, 1
    while error(hi)>target:
        hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if error(mid)<=target:hi=mid
        else:lo=mid
    return hi

def detuning(b,t,r=0):
    """RMS detuning; r is correlation of signed frequency contributions."""
    x,y=28*b,75*t
    return math.sqrt(x*x+y*y+2*r*x*y)

def main():
    old=detuning(1.8,.7)
    e10=bayes_error(10)
    result={'inputs':{'p0':P0,'p1':P1,'magnetic_kHz_per_uT':28,'thermal_abs_kHz_per_K':75},
      'detuning_kHz':{'old_uncorrelated':old,'new_uncorrelated':detuning(1.2,.45),'new_worst_correlation':detuning(1.2,.45,1),'robust_uncorrelated':detuning(.8,.35),'robust_worst_correlation':detuning(.8,.35,1)},
      'iid_binary_readout':{'ten_shot_error':e10,'fifty_independent_bits_ten_shot_any_error':-math.expm1(50*math.log1p(-e10)), 'minimum_fixed_shots_one_bit_1e-4':minimum_shots(1e-4),'minimum_fixed_shots_50_bits_joint_1e-4':minimum_shots(1e-4,50)},
      'zero_failure_trials_95pct':{str(p):math.ceil(math.log(.05)/math.log1p(-p)) for p in (1e-2,1e-4,2e-6)}}
    assert abs(bayes_error(1)-.329)<1e-12
    assert abs(bayes_error(0)-.5)<1e-12
    assert detuning(.8,.35,1)<50
    assert bayes_error(11)<=e10
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
