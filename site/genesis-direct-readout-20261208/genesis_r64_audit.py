"""R64: independent Choi trace-preservation and coherence sensitivity audit.
MODEL ONLY; preserves R62's dressed-basis RWA and ideal phase correction.
The calibrated nominal phase correction is fixed throughout the sweep.
"""
import json, math
import torch as t
import genesis_r62_torch as r

def audit():
    T=30.; det=-.013
    _,U=r.propagate(T,det); D=r.correction(U)
    rows=[]
    for Te in [500.,1000.,2000.,3000.,5000.,10000.,30000.,100000.,math.inf]:
        rho,u=r.propagate(T,det,Te=Te,Tn=100000.)
        m,ch=r.metrics(rho,u,D)
        J=ch.permute(0,2,1,3).reshape(16,16)/4
        # Normalized Choi operator: Tr_output J = I_input / d.
        marginal=t.einsum('iaja->ij',J.reshape(4,4,4,4))
        tp=float((marginal-t.eye(4,dtype=r.C)/4).abs().max())
        herm=float((J-J.mH).abs().max())
        mineig=float(t.linalg.eigvalsh((J+J.mH)/2).min())
        assert tp<1e-9 and herm<1e-9 and mineig>-1e-9
        rows.append(dict(Te_ms=Te/1000 if math.isfinite(Te) else None,**m,choi_tp_max_error=tp,choi_hermiticity_max_error=herm,choi_min_eig=mineig))
    # Compare fixed pulse with infinitely long electron coherence, holding nuclear coherence fixed.
    assert rows[-1]['F_avg']>=rows[0]['F_avg']
    return dict(status='MODEL ONLY',pulse_us=T,detuning_kHz=det*1000,Tn_ms=100,rows=rows)
if __name__=='__main__': print(json.dumps(audit(),indent=2,allow_nan=False))
