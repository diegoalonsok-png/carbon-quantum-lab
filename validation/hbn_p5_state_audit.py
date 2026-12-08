"""HBN-P5: independently test graph and Bell state dephasing, not device validation.
Run: python hbn_p5_state_audit.py
Requires PyTorch. CSV written adjacent to script. All parameters are scenarios.
"""
import torch, math, csv
from pathlib import Path
D=torch.complex128
I=torch.eye(2,dtype=D)
Z=torch.diag(torch.tensor([1.,-1.],dtype=D))
CZ=torch.diag(torch.tensor([1.,1.,1.,-1.],dtype=D))
G=CZ@torch.ones(4,dtype=D)/2
B=torch.tensor([1,0,0,1],dtype=D)/math.sqrt(2)
ops=[torch.kron(I,I),torch.kron(Z,I),torch.kron(I,Z),torch.kron(Z,Z)]
def dephase(psi,t,T2):
    p=(1-math.exp(-t/T2))/2
    rho=sum(w*torch.outer(u@psi,(u@psi).conj()) for w,u in zip([(1-p)**2,p*(1-p),p*(1-p),p*p],ops))
    assert abs(torch.trace(rho).item()-1)<1e-12
    assert torch.linalg.eigvalsh(rho).min()>=-1e-12
    return float(torch.vdot(psi,rho@psi).real)
def j_hz(r,beta): return 51.92e6/r**3*(1-3*math.cos(math.radians(beta))**2)
def t_us(r,beta): return 1e6/(2*abs(j_hz(r,beta)))
def main():
    rows=[]
    for psi,expected in [(G,0.),(B,1.)]:
        assert abs(abs(torch.vdot(psi,ops[3]@psi)).item()**2-expected)<1e-12
    for beta in (90,0):
        for r in (3,4.78,5,7,10):
            j=j_hz(r,beta);t=t_us(r,beta);lam=math.exp(-t/38)
            fg,fb=dephase(G,t,38),dephase(B,t,38)
            assert math.isclose(fg,((1+lam)/2)**2,abs_tol=1e-12)
            assert math.isclose(fb,(1+lam**2)/2,abs_tol=1e-12)
            assert math.isclose(t*1e-6,math.pi/abs(2*math.pi*j),abs_tol=1e-15)
            rows.append([r,beta,j/1e3,t,100*fg,100*fb,100*(fb-fg)])
    with Path(__file__).with_name('hbn_p5_state_audit.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['r_nm','beta_deg','j_kHz','tCZ_us','graph_F_pct','Bell_Phi_plus_F_pct','difference_pp']);w.writerows(rows)
    for row in rows: print(', '.join(f'{x:.6f}' for x in row))
    print('32 explicit assertions passed, plus 40 trace/positivity checks. Torch',torch.__version__)
if __name__=='__main__': main()
