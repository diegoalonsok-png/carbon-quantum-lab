"""Exact finite-horizon likelihood stopping in the archived EN four-class model."""
import math, json, sys
from collections import defaultdict
from pathlib import Path

def solve(K, cap, nodes, epsilon=1e-5):
    A=math.log(3*nodes/epsilon)
    logK=[[math.log(x) for x in row] for row in K]
    rows=[]
    for truth in range(4):
        active={(0,0,0,0):1.0}; correct=wrong=expected=0.
        for n in range(1,cap+1):
            nxt=defaultdict(float)
            expected+=sum(active.values())
            for counts,p in active.items():
                for y in range(4):
                    c=list(counts);c[y]+=1
                    nxt[tuple(c)]+=p*K[truth][y]
            active={}
            for c,p in nxt.items():
                ll=[sum(a*b for a,b in zip(c,row)) for row in logK]
                order=sorted(range(4),key=lambda j:ll[j],reverse=True)
                if ll[order[0]]-ll[order[1]]>=A:
                    if order[0]==truth:correct+=p
                    else:wrong+=p
                else:active[c]=p
        abstain=sum(active.values())
        assert abs(correct+wrong+abstain-1)<1e-12
        rows.append(dict(correct=correct,wrong=wrong,abstain=abstain,mean_shots=expected))
    avg={k:sum(r[k] for r in rows)/4 for k in rows[0]}
    return dict(cap=cap,nodes=nodes,threshold=A,local=avg,all_correct=avg['correct']**nodes,all_accept=(1-avg['abstain'])**nodes,any_wrong=-math.expm1(nodes*math.log1p(-avg['wrong'])),by_truth=rows)

def audit(d):
    K=d['confusion'];a=d['assumptions'];b=d['best']
    assert max(abs(sum(r)-1) for r in K)<1e-12 and min(map(min,K))>0
    assert abs(-a['T2_us']*math.log(a['coherence_amplitude_floor'])-d['window_us'])<1e-10
    assert b['cycle_us']==a['initialization_us']+b['gate_us']+2*(a['mapping_per_bit_us']+b['read_per_bit_us'])+a['reset_us']
    assert sum(r['status']=='screen' for r in d['screen'])==36 and len(d['screen'])==63
    valid=[r for r in d['screen'] if r['status']=='screen' and not r['jobs_wrong'] and not r['jobs_inconclusive']]
    assert b==min(valid,key=lambda r:r['job_mean_us'])
    for r in d['tests'].values():
        assert abs(r['mean_job_us']-r['mean_job_shots']*b['cycle_us'])<1e-9
        assert r['accepted']<=r['nodes']*r['jobs'] and r['errors']<=r['accepted']
    return dict(seed=d['seed'],cycle_us=b['cycle_us'],coherence_amplitude=math.exp(-(b['gate_us']+a['mapping_per_bit_us'])/a['T2_us']),zero_failure_upper95=-math.expm1(math.log(.05)/20000),zero_failure_jobs_for_1e_4=math.ceil(math.log(.05)/math.log1p(-1e-4)),zero_failure_jobs_for_1e_5=math.ceil(math.log(.05)/math.log1p(-1e-5)),data_rate_50_MBps=64*50/b['cycle_us'],cases=[solve(K,c,m) for c in (7,10,15) for m in (1,50)])
if __name__=='__main__':
    print(json.dumps({'status':'MODEL ONLY','method':'exact count-state DP, iid calibrated K and uniform independent classes, no hardware', 'results':[audit(json.loads(Path(p).read_text())) for p in sys.argv[1:]]},indent=2))
