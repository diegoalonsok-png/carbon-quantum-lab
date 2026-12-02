"""CQ-AI03: validation-selected surrogate; synthetic evidence only."""
import json, hashlib
import numpy as np
import pandas as pd
import torch
from torch import nn
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from benchmark_v2 import ROOT, FEATURES, TARGETS

def run():
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    source=ROOT/"ai/chip/chip_dataset.csv"
    df=pd.read_csv(source)
    x=df[FEATURES].to_numpy(float)
    y=df[TARGETS].to_numpy(float)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    # Hold out ambient temperature as an explicit extrapolation challenge.
    ambient=np.flatnonzero(x[:,3]==300)
    pool=np.flatnonzero(x[:,3]!=300)
    dev,test=train_test_split(pool,test_size=.2,random_state=913)
    tr,val=train_test_split(dev,test_size=.25,random_state=914)
    sx=StandardScaler().fit(x[tr])
    sy=StandardScaler().fit(y[tr])
    a=torch.tensor(sx.transform(x),dtype=torch.float32)
    b=torch.tensor(sy.transform(y),dtype=torch.float32)
    def score(p,ids):
        return float(np.mean(np.abs(p[ids]-b[ids].numpy())))
    ridge=Ridge(alpha=1).fit(a[tr].numpy(),b[tr].numpy())
    predictions={"ridge":ridge.predict(a.numpy())}
    for widths in [(64,64),(128,128,64),(128,64)]:
        for lr in [.001,.0003]:
            for activation in [nn.ReLU,nn.SiLU]:
                name=f"{widths}-{lr}-{activation.__name__}"
                ensemble=[]
                for seed in (17,42,101):
                    torch.manual_seed(seed)
                    layers=[]
                    n=len(FEATURES)
                    for w in widths:
                        layers.extend([nn.Linear(n,w),activation()])
                        n=w
                    model=nn.Sequential(*layers,nn.Linear(n,len(TARGETS)))
                    opt=torch.optim.AdamW(model.parameters(),lr=lr,weight_decay=.001)
                    best=float("inf")
                    stale=0
                    for epoch in range(120):
                        model.train()
                        for batch in torch.randperm(len(tr)).split(64):
                            ids=tr[batch.numpy()]
                            opt.zero_grad()
                            loss=nn.functional.mse_loss(model(a[ids]),b[ids])
                            loss.backward()
                            opt.step()
                        model.eval()
                        with torch.no_grad():
                            v=nn.functional.l1_loss(model(a[val]),b[val]).item()
                        if v<best-1e-6:
                            best=v
                            state={k:t.detach().clone() for k,t in model.state_dict().items()}
                            stale=0
                        else:
                            stale+=1
                        if stale>=15: break
                    model.load_state_dict(state)
                    with torch.no_grad(): ensemble.append(model(a).numpy())
                predictions[name]=np.mean(ensemble,axis=0)
    ranking=sorted(predictions,key=lambda k:score(predictions[k],val))
    def report(name,ids):
        if not len(ids): return None
        p=sy.inverse_transform(predictions[name][ids])
        return {"n":len(ids),"normalized_mae":score(predictions[name],ids),
                "mae":dict(zip(TARGETS,np.mean(np.abs(p-y[ids]),axis=0).tolist()))}
    winner=ranking[0]
    out={"id":"CQ-AI03","evidence":"synthetic only","dataset_sha256":hashlib.sha256(source.read_bytes()).hexdigest(),
         "torch":str(torch.__version__),"train_n":len(tr),"validation_n":len(val),
         "validation_ranking":[{"model":k,"normalized_mae":score(predictions[k],val)} for k in ranking],
         "selected":winner,"test":report(winner,test),"ridge_test":report("ridge",test),
         "ambient_holdout":report(winner,ambient),"ridge_ambient":report("ridge",ambient),
         "limitations":"Fixed holdouts must not be used for repeated tuning. Synthetic labels and historical D/E features are not calibrated physical data. No experimental or hardware claims."}
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=="__main__": run()
