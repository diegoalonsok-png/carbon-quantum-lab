"""CQ-TB01: minimal ABC trilayer six-band continuum Hamiltonian.
Koshino & McCann, PRB 80 165409 (2009), doi:10.1103/PhysRevB.80.165409.
Illustrative nearest-neighbour parameters, not fitted to this device.
U is imposed outer-layer onsite energy difference (eV), NOT gate voltage.
No self-consistent screening, remote hopping, interactions or spin.
"""
import json
import torch

def bands(k, u, gamma1=.39, hv=.658):
    # k in nm^-1, hbar*v in eV nm; basis A1 B1 A2 B2 A3 B3.
    k=torch.as_tensor(k,dtype=torch.float64)
    H=torch.zeros((*k.shape,6,6),dtype=torch.float64)
    H.diagonal(dim1=-2,dim2=-1)[...,:]=torch.tensor([u/2,u/2,0,0,-u/2,-u/2],dtype=k.dtype)
    for i,j,v in [(0,1,hv*k),(2,3,hv*k),(4,5,hv*k),(1,2,gamma1),(3,4,gamma1)]:
        H[...,i,j]=v; H[...,j,i]=v
    return torch.linalg.eigvalsh(H)

def gap(u,n=4001,gamma1=.39):
    k=torch.linspace(0,1.5,n,dtype=torch.float64)
    b=bands(k,u,gamma1)
    i=int(b[:,3].argmin()); j=int(b[:,2].argmax())
    assert i not in (n-1,) and j not in (n-1,)
    return float(b[i,3]-b[j,2]),float(k[i])

def run():
    torch.set_num_threads(1)
    assert abs(gap(0)[0])<1e-12
    assert torch.allclose(bands([0],0)[0],torch.tensor([-.39,-.39,0,0,.39,.39],dtype=torch.float64),atol=1e-12)
    rows=[]
    for u in [0,.025,.05,.075,.1,.15,.2]:
        a,k=gap(u); b,_=gap(u,8001); rev,_=gap(-u)
        assert abs(a-b)<2e-6 and abs(a-rev)<1e-10
        vals=[gap(u,gamma1=g)[0] for g in [.35,.39,.43]]
        rows.append(dict(U_eV=u,gap_meV=1000*b,k_min_nm_inv=k,grid_delta_meV=1000*abs(a-b),gamma1_sensitivity_meV=[1000*min(vals),1000*max(vals)]))
    return dict(experiment='CQ-TB01',torch=str(torch.__version__),gamma1_eV=.39,hbar_v_eV_nm=.658,k_max_nm_inv=1.5,rows=rows,limitations='Minimal noninteracting isotropic continuum model; imposed onsite asymmetry, no gate-to-U calibration or quantum device validation.')
if __name__=='__main__':print(json.dumps(run(),indent=2))
