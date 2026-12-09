"""Fixed-calibration dressed-channel detuning sensitivity. MODEL ONLY.
Requires PyTorch, NumPy, SciPy and the archived R62 channel source.
RMS-equivalent offsets are deterministic scenarios, not an averaged noise channel.
"""
import sys, pathlib, json
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent/'genesis-direct-readout-20261208'))
import genesis_r62_torch as r
import torch as t
def main():
    T=27.;det=-.016
    _,u=r.propagate(T,det,steps=800);D=r.correction(u)
    rows=[]
    for label,d,s in [('nominal',0.,1.),('RMS_positive',.0004929131207907408,1.),('RMS_negative',-.0004929131207907408,1.),('stress_positive',.005,1.001),('stress_negative',-.005,.999)]:
        rho,u=r.propagate(T,det+d,s,Te=3000.,Tn=100000.,steps=800)
        m,ch=r.metrics(rho,u,D)
        J=ch.permute(0,2,1,3).reshape(16,16)/4
        err=float((t.einsum('iaja->ij',J.reshape(4,4,4,4))-t.eye(4,dtype=r.C)/4).abs().max())
        assert err<1e-8
        rows.append(dict(case=label,offset_Hz=d*1e6,amplitude=s,**m,choi_tp_max=err))
    return rows
if __name__=='__main__':print(json.dumps(main(),indent=2))
