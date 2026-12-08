"""Independent engineering bounds; illustrative inputs, no device measurements."""
import math, json
from pathlib import Path
from scipy.stats import binom
N=50
p_goal=.999**(1/N)
# Conservative two-level off-resonance envelope, not a compiled gate.
delta=.2 # MHz, assumed closest separation
leak=1e-4
rabi=delta*math.sqrt(leak/(1-leak))
pi_us=1/(2*rabi)
# Bernoulli screening yield: candidate site probability (hypothetical)
yields={}
for p in [.01,.05,.1,.25]:
    lo,hi=50,50
    while binom.sf(49,hi,p)<.95: hi*=2
    while lo<hi:
        m=(lo+hi)//2
        if binom.sf(49,m,p)>=.95: hi=m
        else: lo=m+1
    yields[str(p)]=lo
# Optical photon budget: sample-plane incident power only; efficiency not inferred.
h=6.62607015e-34;c=299792458
photons={str(w):1e-6*(w*1e-9)/(h*c) for w in [532,594,638]}
# Classical payload with illustrative Ethernet overhead
rates=[dict(cycle_us=t,packets_s=N/(t*1e-6),wire_Mbps=N*130*8/(t*1e-6)/1e6) for t in [42100,18485.59099,1000,100,50,10]]
# Requirement for zero failures (one-sided 95% exact binomial)
trials={str(p):math.ceil(math.log(.05)/math.log1p(-p)) for p in [1e-3,1-p_goal,1e-6]}
# illustrative thermal sensitivity: electronics power is NOT optical heat or a measured load
thermal={str(w):N*w for w in [1,5,10]}
assert abs(p_goal**50-.999)<1e-12
assert rabi**2/(rabi**2+delta**2)<=leak+1e-15
assert all(binom.sf(49,k,float(p))>=.95 and binom.sf(49,k-1,float(p))<.95 for p,k in yields.items())
assert abs(rates[4]['wire_Mbps']-1040)<1e-9
assert trials['1e-06']==2995731
out=dict(status='MODEL_ONLY',node_probability_required=p_goal,selectivity_rabi_max_MHz=rabi,rectangular_pi_min_us=pi_us,candidate_sites_for_50_at_95pct=yields,incident_photons_per_second_at_1uW=photons,wire_rates=rates,zero_failure_trials_95pct=trials,illustrative_50_module_electronics_W=thermal,tests=5)
print(json.dumps(out,indent=2))
