"""CQ-DESIGN02: robust design screening, not fabrication approval."""
import json, hashlib
from pathlib import Path
import torch

def run():
    torch.set_num_threads(1)
    source=Path(__file__).parent/"results/cq-multi01.json"
    data=json.loads(source.read_text())
    rows=[]
    # Explicit illustrative process uncertainty, not measured tolerances.
    # Relative placement can shrink a pair gap by twice the placement error.
    for f in data["fronts"]:
        for r in f["front"]:
            for error in (.05,.10,.20):
                rows.append(dict(**r,placement_error_um=error,
                    worst_edge_um=r["edge_margin_um"]-error,
                    worst_spacing_um=r["min_spacing_um"]-2*error))
    # Threshold sensitivity, not a foundry design-rule deck.
    sweeps=[]
    for clearance in (.2,.4,.6):
        for spacing in (1.,1.5,2.):
            for error in (.05,.10,.20):
                eligible=[r for r in rows if r["placement_error_um"]==error and
                          r["worst_edge_um"]>=clearance and r["worst_spacing_um"]>=spacing]
                groups=[]
                for f in data["fronts"]:
                    c=[r for r in eligible if r["channel_um"]==f["channel_um"] and r["optical"]==f["optical"]]
                    if not c: continue
                    x=torch.tensor([[r["sites"],r["worst_edge_um"],r["worst_spacing_um"],
                                     -r["gate_error_v_nm"],-r["hbn_pair_total_nm"]] for r in c],dtype=torch.float64)
                    dom=(x[:,None]>=x[None,:]).all(-1)&(x[:,None]>x[None,:]).any(-1)
                    front=[r for r,k in zip(c,~dom.any(0)) if bool(k)]
                    groups.append({"channel_um":f["channel_um"],"optical":f["optical"],
                                   "screened":len(c),"front":front})
                sweeps.append({"min_edge_um":clearance,"min_spacing_um":spacing,
                               "placement_error_um":error,"eligible":len(eligible),"groups":groups})
    # Monotonicity: tightening any threshold cannot increase feasibility.
    for a in sweeps:
        for b in sweeps:
            keys=("min_edge_um","min_spacing_um","placement_error_um")
            if all(a[k]<=b[k] for k in keys):
                assert a["eligible"]>=b["eligible"]
    return {"id":"CQ-DESIGN02","input_sha256":hashlib.sha256(source.read_bytes()).hexdigest(),
            "torch":str(torch.__version__),"screened_rows":len(rows),"sweeps":sweeps,
            "status":"simulation screening only","unresolved":["foundry rules and process distributions",
            "candidate-specific thermal resistance","NV creation yield","coherence and readout",
            "addressability and microwave crosstalk","coupled electrostatics"],
            "limitations":"Re-screens archived nondominated candidates only; not a complete search. Illustrative tolerances and thresholds are not measured. Sites are not functioning qubits. No candidate is approved for fabrication."}
if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
