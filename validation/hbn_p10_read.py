"""HBN-P10: conditional phase correction at readout, PyTorch.
Input density from optimized P9 Bell cycle; all device parameters hypothetical.
Units MHz and microseconds. No hardware validation.
"""
import torch as T, math, json
from pathlib import Path
T.set_num_threads(1)
D=T.complex128; I=T.eye(2,dtype=D); X=T.tensor([[0,1],[1,0]],dtype=D); Y=T.tensor([[0,-1j],[1j,0]],dtype=D); Z=T.diag(T.tensor([1,-1],dtype=D)); K=lambda a,b:T.kron(a.contiguous(),b.contiguous())
P=[I,X,Y,Z]; B=T.tensor([1,0,0,1],dtype=D)/math.sqrt(2)
def fid(r):return float(T.vdot(B,r@B).real)
def evaluate(r,rate,t1=100,t2=38,read=.01):
    phase=float(T.angle(r[0,3])); phi=phase/2; dt=abs(phi)/(2*math.pi*rate)
    U=T.matrix_exp(-.5j*phi*(K(Z,I)+K(I,Z))); s=U@r@U.mH
    l,b=math.exp(-dt/t2),math.exp(-dt/t1)
    weights=[(1+b+2*l)/4,(1-b)/4,(1-b)/4,(1+b-2*l)/4]
    for q in (0,1):
        ops=[K(a,I) if q==0 else K(I,a) for a in P];s=sum(w*u@s@u.mH for w,u in zip(weights,ops))
    xx,yy,zz=[float(T.trace(s@K(a,a)).real) for a in (X,Y,Z)]
    raw=(1+(1-2*read)**2*(xx-yy+zz))/4
    assert abs(T.trace(s).item()-1)<1e-10 and T.linalg.eigvalsh(s).min()>-1e-10
    return dict(rate_MHz=rate,pulse_ns=dt*1000,B_increment_uT=rate/28024.95*1e6,F=fid(s),raw_Bell_overlap=raw,phase_rad_per_spin=phi)
if __name__=='__main__':
    p=Path(__file__).parent; d=json.loads((p/'hbn_p10_input_density.json').read_text());r=T.tensor(d['real'],dtype=T.float64)+1j*T.tensor(d['imag'],dtype=T.float64)
    assert abs(T.trace(r).item()-1)<1e-10
    upper=float(T.linalg.eigvalsh(r)[-1]);rows=[evaluate(r,f) for f in (.1,1,5,10)]
    ideal=evaluate(r,1e9); assert ideal['F']>=fid(r) and ideal['F']<=upper+1e-10
    assert all(x['F']<=upper+1e-10 for x in rows)
    out=dict(torch=T.__version__,input_fidelity=fid(r),unitary_upper_bound=upper,ideal_phase=ideal['F'],rows=rows,readout_error_per_bit=.01)
    (p/'hbn_p10_results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
