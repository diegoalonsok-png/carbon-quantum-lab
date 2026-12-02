"""CQ-QPU01: classical circuit and effective two-spin model, not NV hardware."""
import json, math, torch
D=torch.complex128
H=torch.tensor([[1,1],[1,-1]],dtype=D)/math.sqrt(2)
I=torch.eye(2,dtype=D); Z=torch.diag(torch.tensor([1,-1],dtype=D))
X=torch.tensor([[0,1],[1,0]],dtype=D)

def single(psi,u,q,n):
    return (u@psi.reshape([2]*n).movedim(q,0).reshape(2,-1)).reshape([2]*n).movedim(0,q).reshape(-1)

def cnot(psi,c,t,n):
    k=torch.arange(2**n); return psi[k^(((k>>(n-1-c))&1)<<(n-1-t))]

def ghz(n):
    p=torch.zeros(2**n,dtype=D);p[0]=1;p=single(p,H,0,n)
    for i in range(1,n):p=cnot(p,0,i,n)
    return p

def run():
    torch.set_num_threads(1)
    rows=[]
    for n in [2,4,8]:
        p=ghz(n);target=torch.zeros_like(p);target[0]=target[-1]=1/math.sqrt(2)
        assert torch.allclose(p,target,atol=1e-12)
        for err in [0,.01,.05,.1]:
            rho=p[:,None]*p.conj()[None,:]; k=torch.arange(2**n)
            for q in range(n):
                sign=(1-2*((k>>(n-1-q))&1)).to(torch.float64);rho=(1-err)*rho+err*sign[:,None]*rho*sign[None,:]
            f=float((target.conj()@rho@target).real);ref=(1+(1-2*err)**n)/2
            assert abs(f-ref)<1e-12 and abs(float(rho.trace().real)-1)<1e-12
            rows.append(dict(qubits=n,phase_flip_probability=err,fidelity=f))
    grover=[]
    for n in [2,4,8]:
        N=2**n;theta=math.asin(1/math.sqrt(N));r=round(math.pi/(4*theta)-.5);p=torch.ones(N,dtype=D)/math.sqrt(N);marked=N-1
        for _ in range(r):p[marked]*=-1;p=2*p.mean()-p
        success=float(p[marked].abs()**2);assert abs(success-math.sin((2*r+1)*theta)**2)<1e-12
        grover.append(dict(qubits=n,iterations=r,marked=marked,success=success))
    # H_eff/h = J ZZ / 4, J in Hz. Conditional phase pi at t=1/(2J).
    J=10000.; t=1/(2*J); U=torch.matrix_exp(-2j*math.pi*J*t*torch.kron(Z,Z)/4)
    s=torch.diag(torch.tensor([1,-1j],dtype=D));cz=torch.diag(torch.tensor([1,1,1,-1],dtype=D));corrected=complex(math.cos(math.pi/4),math.sin(math.pi/4))*torch.kron(s,s)@U
    assert torch.allclose(corrected,cz,atol=1e-12)
    # Autograd demonstration: optimise a single rotation to X, phase invariant.
    a=torch.tensor(.7,dtype=torch.float64,requires_grad=True);opt=torch.optim.Adam([a],lr=.05)
    for _ in range(300):
        opt.zero_grad();loss=1-torch.sin(a/2)**2;loss.backward();opt.step()
    fidelity=float(torch.sin(a.detach()/2)**2);assert fidelity>0.99999999
    return dict(id='CQ-QPU01',torch=str(torch.__version__),ghz=rows,grover=grover,ising=dict(assumed_J_Hz=J,cz_time_us=t*1e6,max_matrix_error=float((corrected-cz).abs().max())),autograd=dict(angle_rad=float(a.detach()),process_overlap=fidelity),limitations='Classical ideal circuit model; independent phase flips after state preparation, not measured NV noise. Ising J is an illustrative assumption, not measured hyperfine coupling; no leakage, control hardware, gate calibration or physical QPU. Grover uses ideal oracle.')
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
