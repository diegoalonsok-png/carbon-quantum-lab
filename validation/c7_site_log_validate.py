"""Validate one row per written site; no imputation or experimental claims."""
import csv,sys,statistics,math
from pathlib import Path
HEADER="site_id,array_xy_um,optical_status,isotope,nv_count,orient_class,B_mT,min_split_MHz,nv_minus_frac,charge_method,t2_hahn_us,t2_dd_us,dd_seq,deer_J_kHz,deer_J_err_kHz,gate_metric,gate_val,gate_err,outcome,exclude_reason,raw_file".split(",")
ENUM={"optical_status":"dark emits unstable crowd","isotope":"15N 14N mixed unknown","orient_class":"aligned misaligned aligned+misaligned aligned+aligned misaligned+misaligned","charge_method":"scc_1000 pl_hist none","gate_metric":"none bell_state_tomo process_tomo irb","outcome":"exclude run0_pass candidate tested","exclude_reason":"no_emission crowd single_nv native_14N_background low_t2 degenerate_axes low_J charge_blink other"}
def number(r,k):
    v=r[k].strip()
    if not v or v.upper()=="NA":return None
    n=float(v)
    if not math.isfinite(n):raise ValueError(k+" not finite")
    return n
def main(path):
    with open(path,newline="",encoding="utf-8-sig") as f:
        rd=csv.DictReader(f)
        if rd.fieldnames!=HEADER:raise ValueError("Unexpected columns")
        rows=list(rd)
    ids=set();emit=[];pairs=[];candidates=[];t2=[]
    for i,r in enumerate(rows,2):
        if None in r or any(v is None for v in r.values()):raise ValueError(f"Row {i}: wrong field count")
        if not r["site_id"] or r["site_id"] in ids:raise ValueError(f"Row {i}: missing or duplicate site_id")
        ids.add(r["site_id"])
        for k,opts in ENUM.items():
            if r[k] and r[k] not in opts.split():raise ValueError(f"Row {i}: invalid {k}")
        if not r["outcome"] or not r["optical_status"]:raise ValueError(f"Row {i}: required status")
        if (r["outcome"]=="exclude")!=bool(r["exclude_reason"]):raise ValueError(f"Row {i}: exclusion reason mismatch")
        for k in ["nv_minus_frac","gate_val"]:
            n=number(r,k)
            if n is not None and not 0<=n<=1:raise ValueError(f"Row {i}: {k} outside [0,1]")
        for k in ["t2_hahn_us","t2_dd_us","deer_J_err_kHz","gate_err","nv_count"]:
            n=number(r,k)
            if n is not None and n<0:raise ValueError(f"Row {i}: negative {k}")
        if number(r,"gate_val") is not None and r["gate_metric"] in ("","none"):raise ValueError(f"Row {i}: gate metric missing")
        if not r["raw_file"]:raise ValueError(f"Row {i}: raw-file reference required")
        if r["optical_status"]=="emits" and r["isotope"]=="15N":
            emit.append(r)
            t=number(r,"t2_hahn_us")
            if t is not None:t2.append(t)
            j=number(r,"deer_J_kHz")
            if number(r,"nv_count")==2 and j is not None and abs(j)>=45:pairs.append(r)
        if r["outcome"] in ("candidate","tested"):candidates.append(r)
    for name,den in [("written",rows),("emitting_15N",emit),("coupled_15N_pairs",pairs)]:
        n=sum(r in den for r in candidates); print(name,len(den),"candidate/tested",n,"ratio",n/len(den) if den else "NA")
    print("Hahn median (site-level)",statistics.median(t2) if t2 else "NA","measured",len(t2),"missing",len(emit)-len(t2))
    print("Run 0:", "STOP" if t2 and statistics.median(t2)<100 else "REVIEW; not a pass")
if __name__=="__main__": main(Path(sys.argv[1]))
