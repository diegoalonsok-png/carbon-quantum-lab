import numpy as np, sqlite3, hashlib, json, tempfile, time
from pathlib import Path

def run(mu0,mu1,shots=30000,limit=200,seed=42):
    rng=np.random.default_rng(seed)
    truth=rng.integers(0,2,(shots,2)); llr=np.zeros((shots,2)); stop=np.zeros((shots,2),int); decision=np.full((shots,2),-1)
    threshold=np.log(19999.)
    for t in range(1,limit+1):
        active=stop==0
        n=rng.poisson(np.where(truth==0,mu0,mu1))
        llr[active]+=(n*np.log(mu0/mu1)-(mu0-mu1))[active]
        done=active & (abs(llr)>=threshold)
        stop[done]=t; decision[done]=(llr[done]<0).astype(int)
    valid=(decision>=0).all(axis=1); wrong=valid & (decision!=truth).any(axis=1)
    elapsed=np.max(np.where(stop==0,limit,stop),axis=1)
    return dict(shots=shots,accepted=int(valid.sum()),rejected=int((~valid).sum()),wrong=int(wrong.sum()),mean_bins=float(elapsed.mean()),p95_bins=float(np.percentile(elapsed,95)),mu0=mu0,mu1=mu1),decision

def storage(decision):
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'data.db'; db=sqlite3.connect(path); db.execute('PRAGMA synchronous=FULL'); db.execute('CREATE TABLE events(id INTEGER PRIMARY KEY,payload TEXT,hash TEXT)'); db.commit()
        start=time.perf_counter(); timings=[]
        for i,row in enumerate(decision[:1000]):
            t=time.perf_counter(); p=json.dumps(row.tolist()); db.execute('INSERT INTO events VALUES(?,?,?)',(i,p,hashlib.sha256(p.encode()).hexdigest())); db.commit(); timings.append((time.perf_counter()-t)*1000)
        db.close(); db=sqlite3.connect(path); rows=db.execute('SELECT * FROM events ORDER BY id').fetchall(); db.close()
        assert len(rows)==1000 and all(hashlib.sha256(p.encode()).hexdigest()==h and json.loads(p)==decision[i].tolist() for i,p,h in rows)
        return dict(recovered=len(rows),corrupt=0,median_commit_ms=float(np.median(timings)),p95_commit_ms=float(np.percentile(timings,95)),elapsed_s=time.perf_counter()-start)
if __name__=='__main__':
    results=[]
    for a,b in [(.4,.1),(.2,.15),(.8,.05)]:
        r,dec=run(a,b); results.append(r)
    print(json.dumps(dict(synthetic=True,scenarios=results,storage=storage(dec)),indent=2))
