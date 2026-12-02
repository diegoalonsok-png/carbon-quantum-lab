"""Publish comparable computational metrics; no claims of physical performance."""
import hashlib
import json
import re
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
def main():
    rows=[]
    for folder in (ROOT/"research/results/benchmark-history").iterdir():
        if not folder.is_dir() or not re.fullmatch(r"[0-9]+(?:-[0-9]+)?",folder.name):
            continue
        manifest=json.loads((folder/"manifest.json").read_text())
        files=manifest["files"]
        for name,digest in files.items():
            assert re.fullmatch(r"cq-[a-z0-9]+\.json",name)
            assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==digest
        a=json.loads((folder/"cq-ai03.json").read_text())
        d=json.loads((folder/"cq-design02.json").read_text())
        s=json.loads((folder/"cq-spin02.json").read_text()) if "cq-spin02.json" in files else None
        rows.append(dict(archive=folder.name,run_id=manifest["run_id"],
            attempt=manifest.get("attempt",1),source_commit=manifest["source_commit"],
            dataset_sha256=a["dataset_sha256"],torch=a["torch"],
            selected=a["selected"],test=a["test"],ridge_test=a["ridge_test"],
            ambient=a["ambient_holdout"],ridge_ambient=a["ridge_ambient"],
            design=dict(evaluations=d["screened_rows"],scenarios=len(d["sweeps"]),
                eligible_min=min(r["eligible"] for r in d["sweeps"]),
                eligible_max=max(r["eligible"] for r in d["sweeps"])),
            spin=None if s is None else dict(cases=s["cases"],rows=s["rows"])))
    rows.sort(key=lambda x:(int(x["run_id"]),x["attempt"]),reverse=True)
    out=ROOT/"site-data/benchmark-history.json"
    out.write_text(json.dumps(dict(schema=1,evidence="synthetic computational screening only",
        comparison_protocol="CQ-AI03 fixed split; repeated runs are reproducibility checks, not fresh blind tests",
        runs=rows),indent=2,allow_nan=False)+"\n")
    print(f"{len(rows)} hash-verified archived runs indexed")

if __name__=="__main__": main()
