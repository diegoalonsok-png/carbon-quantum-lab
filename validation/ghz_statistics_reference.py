"""Independent ideal GHZ protocol and pure-dephasing reference; no C7 device model."""
import math
import json
import numpy as np
from scipy.stats import binom, norm


def run():
    rows = []
    for n in (2, 4, 8):
        d = 2**n
        ghz = np.zeros(d); ghz[0] = ghz[-1] = 1/math.sqrt(2)
        state = np.zeros(d); state[0] = state[d//2] = 1/math.sqrt(2)
        cz_only = state.copy()
        for i in range(n-1):
            for k in range(d):
                if k & (1 << (n-1-i)) and k & (1 << (n-2-i)):
                    cz_only[k] *= -1
            new = np.zeros(d)
            for k in range(d):
                target = k ^ (1 << (n-2-i)) if k & (1 << (n-1-i)) else k
                new[target] = state[k]
            state = new
        fcz = float(abs(ghz @ cz_only)**2)
        fcnot = float(abs(ghz @ state)**2)
        assert abs(fcz-.25) < 1e-12 and abs(fcnot-1) < 1e-12
        rows.append(dict(n=n,cz_only_fidelity=fcz,cnot_chain_fidelity=fcnot))
    g = []
    for w in (1.6, 3.55):
        s = w/(2*math.sqrt(math.log(2)))
        g.append(dict(layer_fwhm_nm=w,relative_sigma_nm=s,window_probability=float(norm.cdf(1.5/s)-norm.cdf(-1.5/s))))
    rng = np.random.default_rng(20261203)
    def beta(m, lo, hi):
        sd=(hi-lo)/4; k=m*(1-m)/sd**2-1
        return rng.beta(m*k,(1-m)*k,4000)
    p=beta(.04,.02,.06)*beta(.5,.4,.6)*.75*beta(.92,.85,.95)*beta(.7,.4,.9)
    tail=binom.sf(63,4624,p)
    assert abs(g[0]['window_probability']-.8814856621257519)<1e-12
    assert abs(g[1]['window_probability']-.5182977042188592)<1e-12
    assert abs(float(tail.mean())-.11157992110130806)<1e-12
    return dict(scope='Ideal state preparation and archived statistical assumptions only',ghz=rows,gaussian=g,mixture=dict(mean_p=float(p.mean()),tail_ge64=float(tail.mean()),mean_pairs=float(4624*p.mean()),monte_carlo_se=float(tail.std(ddof=1)/math.sqrt(len(tail))),tail_at_11400=float(binom.sf(63,11400,p).mean())))

if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
