"""MODEL ONLY: R16 saved pulses, fixed elapsed time, sparse syndrome extraction.
The nuclear controls and final decoder remain ideal. Optical reset proxy only.
"""
import json
from pathlib import Path
import numpy as np
import torch
import genesis_r16 as g
p=Path(__file__).parent

def run(ks, spacing, q=.001, dwell=.005, t2=20000.):
    delta=np.tile(g.freqs,2); d=2*np.pi*(delta[:,None]-delta[None,:]); reset=np.exp(1j*d*dwell)/(1+1j*d*dwell)
    rho=np.outer(g.psi,g.psi.conj()); phase_p=(1-np.exp(-148/t2))/2; reads=0
    for n in range(1,51):
        for op in g.Zops: rho=(1-phase_p)*rho+phase_p*g.act(op,rho)
        if spacing and n%spacing==0:
            def check(r,k):
                a,b=(g.act(x,r)*reset for x in k)
                return [(1-q)*a+q*b,q*a+(1-q)*b]
            new=np.zeros((16,16),complex)
            for i,rr in enumerate(check(rho,ks[0])):
                for j,ss in enumerate(check(rr,ks[1])): new+=g.act(g.C[g.synd[i,j]],ss)
            rho=new; reads+=2
        assert abs(np.trace(rho)-1)<1e-9 and np.linalg.eigvalsh(rho).min()>-1e-9
    return {'F':float(np.trace(g.P@rho).real),'reads':reads}

def main():
    rows=[]
    for name,file in [('nominal','genesis_r16_results.json'),('robust','genesis_r16_robust.json')]:
        v=[torch.atanh(torch.tensor(x['controls'],dtype=g.R)/g.maxamp).reshape(-1) for x in json.loads((p/file).read_text())['gates']]
        for det,scale in [(0,1),(.005,1),(.01,1),(0,1.01),(.005,1.01)]:
            ks=[g.instrument(g.pulse(x,det,scale)[0].numpy(),pair) for x,pair in zip(v,g.pairs)]
            for dwell in (.005,.02):
                for s in (0,1,2,5,10,25,50):
                    rows.append(dict(pulse=name,detuning_kHz=det*1000,scale=scale,dwell_ns=dwell*1000,spacing=s,**run(ks,s,dwell=dwell)))
    (p/'genesis_r17_spacing.json').write_text(json.dumps(rows,indent=2))
    for name in ('nominal','robust'):
        for det,scale in [(0,1),(.005,1),(.01,1),(0,1.01),(.005,1.01)]:
            a=[x for x in rows if x['pulse']==name and x['detuning_kHz']==det*1000 and x['scale']==scale and x['dwell_ns']==5]
            print(name,det,scale,[(x['spacing'],round(100*x['F'],3)) for x in a],flush=True)
    for s in (0,1,2,5,10,25,50):
        a=[x['F'] for x in rows if x['pulse']=='robust' and x['spacing']==s and x['dwell_ns']==5]; print('worst robust',s,min(a),flush=True)
if __name__=='__main__': main()
