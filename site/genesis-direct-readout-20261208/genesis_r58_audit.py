"""R58: analytical sensitivity / statistical audit, MODEL ONLY.
No pulse compilation, no measured parameters, no hardware. Python 3 stdlib.
Effective Bell visibility: exponential independent dephasing of the two
nuclear spins over t_n and of electron during a hypothesized exposure t_e.
This is a sensitivity proxy, not a derivation of the physical gate channel.
The single global two-qubit depolarization g is defined as rho ->
(1-g)*rho + g*I/4; never equate it to per-gate R56 noise.
"""
import math, json

def bell(tn,te,Tn1,Tn2,Te,g):
    v=math.exp(-tn/Tn1-tn/Tn2-te/Te)
    return (1-g)*(1+v)/2+g/4

def zero_fail(q,alpha=.05):
    return math.ceil(math.log(alpha)/math.log1p(-q))

def main():
    n=50; goal=.999; p=.999**(1/n)
    correct_high=.9769013514485707 # re-executed R56/R57 joint_read
    accepted_high=.976904756492583
    cond_high=correct_high/accepted_high
    rows=[dict(electron_T2_ms=e*1000,electron_exposure_us=t*1e6,
               bell_F=bell(250e-6,t,.1,.1,e,g),g=g)
          for e in [.001,.003,.01] for t in [0,25e-6,75e-6,250e-6]
          for g in [.002,.0001]]
    # Sampling: accepted independent Bernoulli shots, worst case p=1/2.
    samp=[dict(accepted_shots=k,max_SE=.5/math.sqrt(k),normal_95_halfwidth=1.96*.5/math.sqrt(k)) for k in [1000,10000,100000,1000000]]
    # Time assumptions only; 42.1 ms excludes overhead and includes fixed reads.
    duration=[dict(shots=k,one_node_seconds=k*.0421,balanced_50_seconds=math.ceil(k/50)*.0421) for k in [1000,1000000]]
    trials=[dict(q=q,trials_zero_fail=zero_fail(q)) for q in [1e-3,1e-5,1e-6,1-p]]
    common=[dict(c=c,required_node=(goal/(1-c))**(1/n) if c<=1-goal else None) for c in [0,.0001,.0005,.001,.002]]
    assert abs(bell(0,0,1,1,1,.002)-.9985)<1e-12
    assert bell(250e-6,75e-6,.1,.1,.003,.0001)<bell(250e-6,0,.1,.1,.003,.0001)
    assert zero_fail(1e-6)==2995731
    assert abs(p**50-goal)<1e-12
    assert abs(correct_high**50-.31083901236740474)<1e-12
    assert abs(samp[0]['max_SE']-.015811388300841896)<1e-12
    assert common[-1]['required_node'] is None
    return dict(status='MODEL_ONLY',required_node=p,high_threshold_correct_per_node=correct_high,high_threshold_acceptance_per_node=accepted_high,high_threshold_conditional_correct=cond_high,bell_sensitivity=rows,sampling=samp,duration=duration,zero_failure_trials=trials,common_outage=common,tests=7)
if __name__=='__main__': print(json.dumps(main(),indent=2))
