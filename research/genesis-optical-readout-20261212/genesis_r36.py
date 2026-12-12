"""GENESIS EE end-to-end synthetic benchmark. No quantum hardware or physical outage."""
import argparse,json,math,os,platform,sqlite3,subprocess,sys,time
from pathlib import Path
import numpy as np
import scipy
from scipy.stats import beta
from genesis_r29 import evolve
from event_recovery_r16 import Builder,digest
SEED=20261212
BASES=('XX','YY','XY','YX','ZZ')
CFG=[('nominal',1000,2440.,.01,.4,.1),('longer_delay',500,2440.,1.,.4,.1),('high_contrast',500,4340.,.01,.8,.05),('low_contrast',500,2440.,.01,.2,.15)]
BINS=200; THRESHOLD=math.log(19999.)
def schedule(i):
    a=np.array(list(BASES)*(CFG[i][1]//5)); np.random.default_rng(np.random.SeedSequence([SEED,i,999999])).shuffle(a); return a

def cycle(i,s,basis):
    name,n,t2,t,mu0,mu1=CFG[i]
    # Ideal |00> -> H -> CNOT; R29 evolves the resulting Bell state.
    H=np.array([[1,1],[1,-1]])/np.sqrt(2)
    CNOT=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
    psi=CNOT@np.kron(H,np.eye(2))@np.array([1,0,0,0]); assert np.allclose(psi,[2**-.5,0,0,2**-.5])
    c,f=evolve(t,t2)
    corr={'XX':c,'YY':-c,'XY':0.,'YX':0.,'ZZ':1.}[basis]
    rng=np.random.default_rng(np.random.SeedSequence([SEED,i,s])); a=int(rng.integers(2)); b=a if rng.random()<(1+corr)/2 else 1-a
    # R17 Poisson likelihood adapted to fixed acquisition window.
    q=[]
    for bit in (a,b):
        count=int(rng.poisson(BINS*(mu0 if bit==0 else mu1))); llr=count*math.log(mu0/mu1)-BINS*(mu0-mu1)
        d=int(llr<0) if abs(llr)>=THRESHOLD else None
        q.append(dict(bit=d,photons=dict(count=count,bins=BINS,basis=basis,synthetic_truth=bit,llr=llr,model_C=c,model_F=f)))
    return q

def worker(out,i,start,end,crash):
    name=CFG[i][0]; bases=schedule(i); b=Builder(str(out/'events.sqlite')); times=[]
    for s in range(start,end):
        q=cycle(i,s,str(bases[s])); t=time.perf_counter(); b.ingest(name,s,0,**q[0])
        if crash and s==start: os._exit(77)
        assert b.ingest(name,s,1,**q[1]); assert b.recover(name,s)==q
        times.append((time.perf_counter()-t)*1000)
        # Discard simulated state; actual database close/reopen.
        del q; b.close(); b=Builder(str(out/'events.sqlite'))
    b.close(); print(json.dumps(times))

def run(out):
    out.mkdir(parents=True,exist_ok=False); start=time.perf_counter(); env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def invoke(i,a,b,crash=False):
        p=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--out',str(out.resolve()),'--worker',str(i),str(a),str(b)]+(['--crash'] if crash else []),env=env,capture_output=True,text=True)
        if crash: assert p.returncode==77,(p.returncode,p.stderr); return p.returncode
        if p.returncode: raise RuntimeError(p.stderr)
        return json.loads(p.stdout)
    exit_code=invoke(0,0,1,True)
    with sqlite3.connect(out/'events.sqlite') as db:
        assert db.execute('SELECT count(*) FROM fragments').fetchone()[0]==1
        assert db.execute('SELECT count(*) FROM events').fetchone()[0]==0
    results=[]
    for i,(name,n,t2,t,mu0,mu1) in enumerate(CFG):
        times=[]
        for a in range(0,n,250): times+=invoke(i,a,min(a+250,n))
        with sqlite3.connect(out/'events.sqlite') as db:
            rows=db.execute('SELECT shot,payload,hash FROM events WHERE run=? ORDER BY shot',(name,)).fetchall()
            fr=db.execute('SELECT shot,channel,payload,hash FROM fragments WHERE run=? ORDER BY shot,channel',(name,)).fetchall()
            assert db.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
        assert len(rows)==n and len(fr)==2*n and [x[0] for x in rows]==list(range(n))
        bases=schedule(i); by={b:{'truth':[],'decoded':[]} for b in BASES}; acc=wrong=0; model=[]
        for s,p,h in rows:
            assert digest(p)==h; q=json.loads(p); assert q==cycle(i,s,str(bases[s]))
            for ch in (0,1):
                sh,ch2,fp,fh=fr[2*s+ch]; assert (sh,ch2)==(s,ch) and digest(fp)==fh and json.loads(fp)==q[ch]
            basis=q[0]['photons']['basis']; truth=[x['photons']['synthetic_truth'] for x in q]; dec=[x['bit'] for x in q]; model.append(q[0]['photons']['model_C'])
            by[basis]['truth'].append(1 if truth[0]==truth[1] else -1)
            if None not in dec:
                acc+=1; wrong+=int(dec!=truth); by[basis]['decoded'].append(1 if dec[0]==dec[1] else -1)
        def tomo(k):
            c={b:float(np.mean(v[k])) if v[k] else None for b,v in by.items()}
            if any(v is None for v in c.values()): return dict(correlations=c,C=None,F=None)
            return dict(correlations=c,C=.5*math.hypot(c['XX']-c['YY'],c['XY']+c['YX']),F=(1+c['ZZ']+c['XX']-c['YY'])/4)
        success=acc-wrong; lower=float(beta.ppf(.05,success,n-success+1)) if success else 0.
        results.append(dict(name=name,cycles=n,T2_us=t2,delay_us=t,mu0=mu0,mu1=mu1,C_first=model[0],C_last=model[-1],C_min=min(model),C_max=max(model),target_met_model=model[0]>=.99999,accepted=acc,rejected=n-acc,wrong_accepted=wrong,correct=success,correct_all_fraction=success/n,one_sided_95_lower_success=lower,events_recovered=n,fragments_recovered=2*n,corrupt=0,truth_tomography=tomo('truth'),decoded_tomography=tomo('decoded'),basis_counts={k:{'all':len(v['truth']),'accepted':len(v['decoded'])} for k,v in by.items()},median_commit_verify_ms=float(np.median(times)),p95_commit_verify_ms=float(np.percentile(times,95)),worker_processes=math.ceil(n/250)))
        print('Completed',name,n,flush=True)
    result=dict(synthetic=True,seed=SEED,bins=BINS,threshold=THRESHOLD,versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,sqlite=sqlite3.sqlite_version),crash_recovery=dict(exit_code=exit_code,partial_fragments=1,completed_events_before_restart=0,resumed_event_verified=True),scenarios=results,wall_seconds=time.perf_counter()-start,limitations=['Ideal H/CNOT and reduced R29 dephasing; no gate errors or bath memory.','Stationary Poisson photon counts, fixed window; no laser dynamics, time tags or calibrated latency.','Quantum reset simulated each cycle; real database reopening each cycle, actual subprocess restart every 250 cycles, one injected process exit; not physical power failure.','Finite synthetic tomography may exceed physical bounds; accepted-only tomography may be biased. No measured coherence.','Classical confidence bounds assume independent Bernoulli trials in the synthetic model.'])
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--out',required=True,type=Path); p.add_argument('--worker',nargs=3,type=int); p.add_argument('--crash',action='store_true'); a=p.parse_args()
    if a.worker: worker(a.out,*a.worker,a.crash)
    else: run(a.out)
