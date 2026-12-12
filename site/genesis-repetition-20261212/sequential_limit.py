"""GENESIS EN: exact finite-horizon sequential decoder under archived iid synthetic K.
No physical calibration, no hardware performance. Python standard library.
Compare posterior stop to likelihood-ratio stop with Ville/union bound.
"""
import json, math
from collections import defaultdict

K=((.9093878063365437,.03591062712399958,.04599851426272617,.008703052276734229),
(.05803092172231931,.8872675117382217,.009983086945164657,.044718479594295646),
(.06835486874169792,.009747027064512644,.8870314518575698,.034866652336221104),
(.011574637142735395,.06652725866347503,.05643937152474845,.8654587326690402))
LOGK=tuple(tuple(math.log(x) for x in r) for r in K)

def evaluate(cap, rule, epsilon=1e-4):
    assert cap>=1 and rule in ("posterior","LR") and 0<epsilon<1
    assert all(abs(sum(r)-1)<1e-12 for r in K)
    live={(0,0,0,0):[1.0]*4}
    good,bad,reject,mean=([0.0]*4 for _ in range(4))
    for n in range(1,cap+1):
        next_states=defaultdict(lambda:[0.0]*4)
        for counts,mass in live.items():
            for y in range(4):
                c=list(counts); c[y]+=1
                v=next_states[tuple(c)]
                for h in range(4): v[h]+=mass[h]*K[h][y]
        live={}
        for c,mass in next_states.items():
            ll=[sum(k*x for k,x in zip(c,row)) for row in LOGK]
            h=max(range(4),key=ll.__getitem__)
            posterior=1/sum(math.exp(x-ll[h]) for x in ll)
            accept=(posterior>=1-epsilon if rule=="posterior" else
                    all(ll[h]-x>=math.log(3/epsilon) for i,x in enumerate(ll) if i!=h))
            if accept:
                for i,m in enumerate(mass):
                    (good if i==h else bad)[i]+=m
                    mean[i]+=n*m
            elif n==cap:
                for i,m in enumerate(mass):
                    reject[i]+=m;mean[i]+=n*m
            else: live[c]=mass
    assert all(abs(g+b+r-1)<1e-12 for g,b,r in zip(good,bad,reject))
    if rule=="LR": assert max(bad)<=epsilon+1e-12
    return dict(cap=cap,rule=rule,good=good,wrong=bad,reject=reject,mean_cycles=mean,
        worst_unconditional_failure=max(b+r for b,r in zip(bad,reject)),
        worst_wrong=max(bad))

def main():
    rows=[evaluate(n,r) for n in (10,16,20,30) for r in ("posterior","LR")]
    assert abs(rows[7]["worst_unconditional_failure"]-3.396149273748872e-5)<1e-12
    # Illustrative adversarial common failure: entire job fails with probability c.
    baseline=rows[7]["worst_unconditional_failure"]
    floor=[dict(c=c,total_failure=c+(1-c)*baseline) for c in (0,1e-5,1e-4,1e-3)]
    print(json.dumps(dict(scope="iid synthetic archived LATE K, deterministic hypotheses, no device data",
        channel=K,epsilon=1e-4,rows=rows,common_failure_scenario=floor),indent=2))
if __name__=="__main__":main()
