"""Conditional project schedule and staged budget; no measured durations or vendor quotes."""
import json, math
from scipy.stats import binom
TASKS=[('A','Requirements and safety review',4,[]),('B','Isotopic CVD and defect processing',12,['A']),('C','Confocal and MW/RF testbench',10,['A']),('D','Candidate screening',8,['B','C']),('E','Hyperfine and coherence characterization',4,['D']),('F','Coherent control and CZ calibration',10,['E']),('G','Optical mapping and nuclear survival',10,['E']),('H','FPGA and CPU interface',6,['C']),('I','Integrated single-node qualification',6,['F','G','H']),('J','Two-to-four-node qualification',10,['I']),('K','Ten-node qualification',12,['J']),('L','Fifty-node integration',20,['K']),('M','Independent acceptance tests',8,['L'])]
def schedule(factor):
    rows={}
    for key,name,w,deps in TASKS:
        d=math.ceil(w*factor); start=max((rows[x]['finish'] for x in deps),default=0)
        rows[key]=dict(id=key,task=name,weeks=d,dependencies=deps,start=start,finish=start+d)
    total=max(r['finish'] for r in rows.values())
    for key in reversed(rows):
        row=rows[key]; successors=[r for r in rows.values() if key in r['dependencies']]
        lf=min((r['late_start'] for r in successors),default=total)
        row['late_start']=lf-row['weeks']; row['float']=row['late_start']-row['start']
        row['critical']=row['float']==0
    return dict(duration_weeks=total,tasks=list(rows.values()))
def screen(k,p=.05):
    lo=hi=k
    while binom.sf(k-1,hi,p)<.95: hi*=2
    while lo<hi:
        m=(lo+hi)//2
        if binom.sf(k-1,m,p)>=.95: hi=m
        else: lo=m+1
    return lo
def main():
    # Cumulative allocations, not incremental addition of the earlier standalone pilot estimate.
    stages=[]; prior=0
    for k,shared,staff,task in [(1,100000,80000,'I'),(4,130000,150000,'J'),(10,170000,250000,'K'),(50,250000,500000,'M')]:
        N=screen(k); total=round(1.3*(N*300+k*18000+shared+staff),2)
        stages.append(dict(modules=k,candidates=N,probability_enough=float(binom.sf(k-1,N,.05)),shared_USD=shared,staff_USD=staff,cumulative_USD=total,incremental_USD=round(total-prior,2),gate=task)); prior=total
    s={name:schedule(f) for name,f in [('accelerated',.75),('reference',1),('extended',1.5)]}
    assert stages[-1]['cumulative_USD']==2627430 and stages[0]['cumulative_USD']==280410
    assert all(x['probability_enough']>=.95 for x in stages)
    assert sum(x['incremental_USD'] for x in stages)==stages[-1]['cumulative_USD']
    assert s['reference']['duration_weeks']==94
    thermal={'historical_kHz_K':74.2,'corrected_kHz_K':75.,'corrected_1kHz_mK':1000/75.,'corrected_rss_Hz':math.hypot(280.24,375.,129.56807881444945,100.)}
    return dict(status='MODEL ONLY / TRL 2',qualification='Planning scenarios only; no probability distribution for duration or overall success; unlimited parallel resources assumed in CPM; gate failure stops project',schedules=s,staged_costs=stages,thermal_sensitivity=thermal)
if __name__=='__main__':print(json.dumps(main(),indent=2))
