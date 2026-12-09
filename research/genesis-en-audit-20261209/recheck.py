"""Independent arithmetic and stopping audit. Standard library only."""
import math, json, sys, platform
from collections import defaultdict
from pathlib import Path

def stopping(K, nmax, m):
    A=math.log(3*m/1e-5)
    logs=[[math.log(v) for v in row] for row in K]
    rows=[]
    for true in range(4):
        active={(0,0,0,0):1.}; right=wrong=0.
        for _ in range(nmax):
            nxt=defaultdict(float)
            for c,p in active.items():
                for y in range(4):
                    z=list(c);z[y]+=1;nxt[tuple(z)]+=p*K[true][y]
            active={}
            for c,p in nxt.items():
                ll=[sum(x*y for x,y in zip(c,row)) for row in logs]
                order=sorted(range(4),key=ll.__getitem__,reverse=True)
                if ll[order[0]]-ll[order[1]]>=A:
                    if order[0]==true:right+=p
                    else:wrong+=p
                else:active[c]=p
        abstain=sum(active.values());assert abs(right+wrong+abstain-1)<1e-12
        rows.append((right,wrong,abstain))
    r,w,a=(sum(x[i] for x in rows)/4 for i in range(3))
    return dict(nodes=m,cap=nmax,correct=r,wrong=w,abstain=a,conditional_correct=r/(r+w),all_correct=r**m)

def audit(d):
    a,b,K=d['assumptions'],d['best'],d['confusion']
    assert all(min(r)>0 and abs(sum(r)-1)<1e-12 for r in K)
    qsw=-a['T2_us']*math.log(a['coherence_amplitude_floor'])
    assert abs(qsw-d['window_us'])<1e-10
    assert b['cycle_us']==a['initialization_us']+b['gate_us']+2*(a['mapping_per_bit_us']+b['read_per_bit_us'])+a['reset_us']
    assert len(d['screen'])==63 and sum(x['status']=='screen' for x in d['screen'])==36
    assert b==min((x for x in d['screen'] if x['status']=='screen' and not x['jobs_wrong'] and not x['jobs_inconclusive']),key=lambda x:x['job_mean_us'])
    for x in d['tests'].values():assert abs(x['mean_job_us']-x['mean_job_shots']*b['cycle_us'])<1e-9
    return dict(seed=d['seed'],qsw_us=qsw,cycle_us=b['cycle_us'],coherence_amplitude=math.exp(-(b['gate_us']+a['mapping_per_bit_us'])/a['T2_us']),payload_MBps=3200/b['cycle_us'],cases=[stopping(K,10,m) for m in (1,50)])
if __name__=='__main__':
    print(json.dumps(dict(status='MODEL ONLY',python=platform.python_version(),bound_20000=-math.expm1(math.log(.05)/20000),n_1e4=math.ceil(math.log(.05)/math.log1p(-1e-4)),n_1e5=math.ceil(math.log(.05)/math.log1p(-1e-5)),results=[audit(json.loads(Path(p).read_text())) for p in sys.argv[1:]]),indent=2))
