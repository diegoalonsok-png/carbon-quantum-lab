"""Reproducible synthetic surrogate benchmark, not a physical device controller."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from torch import nn
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.model_selection import train_test_split

ROOT=Path(__file__).resolve().parents[2]
FEATURES=["V_plus_V","V_minus_V","Vsd_mV","T_K","D_V_nm","E_V_nm","fuga_pA","ruido_0_1"]
TARGETS=["bandgap_meV","Isd_nA","T2_us","estabilidad_NV_0_1"]

def train(seed, x, y):
    torch.manual_seed(seed)
    tr, te=train_test_split(np.arange(len(x)),test_size=.25,random_state=seed)
    sx=StandardScaler().fit(x[tr]); sy=StandardScaler().fit(y[tr])
    a=torch.tensor(sx.transform(x[tr]),dtype=torch.float32)
    b=torch.tensor(sy.transform(y[tr]),dtype=torch.float32)
    model=nn.Sequential(nn.Linear(8,128),nn.ReLU(),nn.Linear(128,128),nn.ReLU(),nn.Linear(128,64),nn.ReLU(),nn.Linear(64,4))
    opt=torch.optim.Adam(model.parameters(),lr=.001)
    for epoch in range(60):
        for ids in torch.randperm(len(a)).split(64):
            opt.zero_grad(); loss=nn.functional.mse_loss(model(a[ids]),b[ids]); loss.backward(); opt.step()
    model.eval()
    with torch.no_grad():
        pred=sy.inverse_transform(model(torch.tensor(sx.transform(x[te]),dtype=torch.float32)).numpy())
    ridge=Ridge(alpha=1).fit(sx.transform(x[tr]),sy.transform(y[tr]))
    base=sy.inverse_transform(ridge.predict(sx.transform(x[te])))
    room=x[te,3]==300
    def metrics(p,mask):
        return dict(zip(TARGETS,np.mean(np.abs(p[mask]-y[te][mask]),axis=0).astype(float).tolist())) if mask.any() else None
    return {"seed":seed,"train_n":len(tr),"test_n":len(te),"room_test_n":int(room.sum()),"mae":metrics(pred,np.ones(len(te),dtype=bool)),"ridge_mae":metrics(base,np.ones(len(te),dtype=bool)),"room_mae":metrics(pred,room),"room_ridge_mae":metrics(base,room)}

def main():
    p=argparse.ArgumentParser();p.add_argument("--output",default=str(ROOT/"research/results/cq-ai02.json")); args=p.parse_args()
    torch.set_num_threads(1);torch.use_deterministic_algorithms(True)
    source=ROOT/"ai/chip/chip_dataset.csv";df=pd.read_csv(source)
    x=df[FEATURES].to_numpy(dtype=np.float64);y=df[TARGETS].to_numpy(dtype=np.float64)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    # Preserve historical label convention; D/E columns are NOT physical displacement or NV fields.
    result={"id":"CQ-AI02","evidence":"synthetic surrogate benchmark only","dataset_sha256":hashlib.sha256(source.read_bytes()).hexdigest(),"rows":len(df),"room_rows":int((x[:,3]==300).sum()),"torch":torch.__version__,"feature_warning":"Historical D/E labels retained for comparability; not calibrated electrostatic fields.","runs":[train(s,x,y) for s in (17,42,101)],"limitations":"Random held-out synthetic rows do not establish experimental generalisation. No hardware, no voltage commands, no claim of quantum advantage."}
    out=Path(args.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n");print(json.dumps(result,indent=2))
if __name__=="__main__":main()
