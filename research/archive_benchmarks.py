"""Archive successful synthetic benchmark outputs; never promote physical claims."""
import argparse
import hashlib
import json
import math
from pathlib import Path

def finite_tree(x):
    if isinstance(x, dict):
        return all(finite_tree(v) for v in x.values())
    if isinstance(x, list):
        return all(finite_tree(v) for v in x)
    return not isinstance(x, float) or math.isfinite(x)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--run",required=True)
    p.add_argument("--sha",required=True)
    p.add_argument("--attempt",type=int,default=1)
    a=p.parse_args()
    assert a.run.isdigit()
    assert len(a.sha)==40 and all(c in "0123456789abcdef" for c in a.sha)
    assert a.attempt>=1
    root=Path("research/results/benchmark-history")/(a.run if a.attempt==1 else f"{a.run}-{a.attempt}")
    manifest={"run_id":a.run,"source_commit":a.sha,"attempt":a.attempt,"evidence":"synthetic computational screening only","files":{}}
    payload={}
    for name,expected in (("cq-ai02","CQ-AI02"),("cq-ai03","CQ-AI03"),("cq-design02","CQ-DESIGN02"),("cq-spin02","CQ-SPIN02")):
        raw=Path(name+".json").read_bytes()
        obj=json.loads(raw)
        assert obj["id"]==expected and finite_tree(obj)
        payload[name+".json"]=raw
        manifest["files"][name+".json"]=hashlib.sha256(raw).hexdigest()
    assert json.loads(payload["cq-ai02.json"])["dataset_sha256"]==json.loads(payload["cq-ai03.json"])["dataset_sha256"]
    payload["manifest.json"]=(json.dumps(manifest,indent=2)+"\n").encode()
    root.mkdir(parents=True,exist_ok=True)
    for name,raw in payload.items():
        dest=root/name
        if dest.exists():
            assert dest.read_bytes()==raw, "Archive collision"
        else:
            dest.write_bytes(raw)
    print(root)

if __name__=="__main__":
    main()
