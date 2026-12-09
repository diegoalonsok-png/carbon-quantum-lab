"""Conditional engineering scenarios for modular diamond registers. MODEL ONLY.
USD planning allowances, not vendor quotations; probabilities assumed, not measured.
Requires Python 3 and SciPy. No physical device or full-cycle fidelity claim.
"""
import json, math
from scipy.stats import binom

def candidates(k,p,confidence=.95):
    lo=hi=k
    while binom.sf(k-1,hi,p)<confidence: hi*=2
    while lo<hi:
        m=(lo+hi)//2
        if binom.sf(k-1,m,p)>=confidence: hi=m
        else: lo=m+1
    assert binom.sf(k-1,lo,p)>=confidence and binom.sf(k-1,lo-1,p)<confidence
    return lo

def main():
    scenarios=[('favourable',.25,100,8000,50000,100000,30000,200000,.2),
               ('reference',.05,300,18000,100000,250000,80000,500000,.3),
               ('adverse',.01,1000,40000,200000,600000,160000,1200000,.4)]
    budget=[]
    for name,p,screen,module,shared1,shared50,staff1,staff50,reserve in scenarios:
        for k,shared,staff in [(1,shared1,staff1),(50,shared50,staff50)]:
            n=candidates(k,p); subtotal=shared+staff+k*module+n*screen
            total=subtotal*(1+reserve)
            budget.append(dict(scenario=name,modules=k,assumed_candidate_acceptance=p,candidates=n,probability_enough_accepted=float(binom.sf(k-1,n,p)),screening_USD=n*screen,installed_modules_USD=k*module,shared_USD=shared,staff_USD=staff,reserve=reserve,total_USD=round(total,2),per_pair_USD=round(total/k,2),per_nuclear_qubit_USD=round(total/(2*k),2)))
    p=.9999828276262839; goal=.999; n=50; base=p**n; cycle=.025527
    common=[dict(c=c,all50_read=(1-c)*base,required_per_node=(goal/(1-c))**(1/n) if c<=1-goal else None) for c in [0,.0001,.0002,.0005,.001,.002]]
    yield_curve=[dict(candidates=k,p_accept=p0,probability_50=float(binom.sf(49,k,p0))) for p0 in [.01,.05,.25] for k in [100,250,500,1000,2000,5000,10000]]
    chain=[dict(stage_probabilities=[a,b,c,d],joint=a*b*c*d) for a,b,c,d in [(.9,.9,.9,.9),(.8,.5,.2,.7),(.5,.2,.1,.5)]]
    out=dict(status='MODEL ONLY / TRL 2',budget=budget,yield_curve=yield_curve,illustrative_conditional_milestone_chain=chain,readout=dict(p=p,all50=base,max_common_failure=1-goal/base,common_sweep=common,required_per_node=goal**(1/n),time_scaled_best=.998748851680073),timing=dict(partial_cycle_ms=cycle*1000,aggregate_shots_s=n/cycle,wire_Mbps=n/cycle*130*8/1e6,one_million_balanced_seconds=1e6*cycle/n,with_extra_5ms_shots_s=n/(cycle+.005)),optics=dict(bright_mean=4*.75,dark_mean=.05*.75,incident_photons_s_1uW_594nm=1e-6*594e-9/(6.62607015e-34*299792458)),field_equivalent_uT={str(k):k/28024*1000 for k in [.1,1,5]},zero_failure_trials_95={str(q):math.ceil(math.log(.05)/math.log1p(-q)) for q in [1e-6,1-goal**(1/n),.001]},sampling_max_SE={str(k):.5/math.sqrt(k) for k in [1000,1000000]})
    assert abs(base-.9991417424557234)<1e-12
    assert 0<out['readout']['max_common_failure']<.0002
    assert all(b['probability_enough_accepted']>=.95 for b in budget)
    assert out['zero_failure_trials_95']['1e-06']==2995731
    return out
if __name__=='__main__': print(json.dumps(main(),indent=2))
