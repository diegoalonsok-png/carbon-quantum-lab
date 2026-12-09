"""One-factor sensitivity and conditional readout threshold; no physical calibration."""
import json
from scipy.optimize import brentq
from cycle_model import optical, pair_instrument
import numpy as np

def p50(ion,rec,q):
    R=pair_instrument(optical(.75,ion,rec),q,15).sum(2)
    return float(np.diag(R).min()**50)

def main():
    q0=1e-6
    cases=[dict(ion_per_ms=a,recomb_per_ms=b,q=q,all50=p50(a,b,q)) for a,b,q in [(0,0,q0),(.01,0,q0),(0,.01,q0),(.01,.01,q0),(0,0,1.5e-6),(.01,.01,1.5e-6)]]
    # First sampled crossing on the symmetric-rate axis; no global monotonicity claim.
    grid=np.linspace(0,.1,101); vals=[p50(x,x,q0) for x in grid]; crossings=[(a,b) for a,b,fa,fb in zip(grid[:-1],grid[1:],vals[:-1],vals[1:]) if fa>=.999 and fb<.999]
    root=float(brentq(lambda x:p50(x,x,q0)-.999,*crossings[0],xtol=1e-13)); assert abs(p50(root,root,q0)-.999)<1e-10
    return dict(status='MODEL ONLY',cases=cases,first_sampled_symmetric_rate_crossing_per_ms=root,grid_points=len(grid),target=.999)
if __name__=='__main__':print(json.dumps(main(),indent=2))
