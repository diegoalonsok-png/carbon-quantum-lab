"""CQ-NV03: conditional phenomenological T2 sensitivity. Not experimental calibration."""
import json
def t2(n,clean,area=144):
    if not 0<=clean<=1 or n<1 or area<=0: raise ValueError("invalid inputs")
    return 280/(1+2*n/area+1.05*(1-clean))
def run():
    rows=[dict(sites=n,cleanliness_index=l,T2_us=t2(n,l)) for n in (20,25) for l in (.7,.85,.9)]
    return dict(id="CQ-NV03",version="v1.1-dev",evidence="author-supplied phenomenological model; arithmetic verified only",channel_um=[12,12],target_sites=25,pitch_um=2,depth_nm=10,rows=rows,limitations=["Cleanliness is an uncalibrated index, not necessarily AFM clean-area fraction.","Coefficients have no independent experimental fit; density is nominal target-site density, not measured spin bath density.","No measured T2, temperature dependence, occupancy, or independent Monte Carlo reproduction.","Do not infer sensor sensitivity or quantum memory capacity directly from site count."],process_hypotheses=["Evaluate dry transfer and pre-transfer hBN anneal in qualified laboratory against matched controls; no qualified recipe asserted.","Proposed AFM visible-defect area threshold 15 percent is a screening metric, not a calibrated predictor of coherence." ])
if __name__=="__main__": print(json.dumps(run(),indent=2))
