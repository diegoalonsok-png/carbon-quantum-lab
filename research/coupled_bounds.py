"""CQ-BOUNDS01: finite strip, nonlinear thermal and spin dipole bounds; hypothetical only."""
import json, math, torch, scipy
from scipy.integrate import quad
D=torch.float64
MU=4*math.pi*1e-7

def run():
    torch.set_num_threads(1)
    # Uniform sheet current, centre-axis field, finite length; no return path.
    grid=torch.cartesian_prod(*[torch.tensor(x,dtype=D) for x in ([.2,1,5],[5,10,12],[10,20,30,50],[14.1,100,1000])])
    w,L,z,I=(grid*torch.tensor([1e-6,1e-6,1e-9,1e-9],dtype=D)).T
    def field(n):
        x=(torch.arange(n,dtype=D)+.5)/n-.5
        r2=(w[:,None]*x)**2+z[:,None]**2
        return MU*I/(4*math.pi)*(L[:,None]*z[:,None]/(r2*torch.sqrt((L[:,None]/2)**2+r2))).mean(1)
    b=field(16384); coarse=field(8192)
    infinite=MU*I/(math.pi*w)*torch.atan(w/(2*z))
    ref=torch.tensor([MU*i/(4*math.pi)*quad(lambda u:l*zz/(((ww*u)**2+zz**2)*math.sqrt((l/2)**2+(ww*u)**2+zz**2)),-.5,.5,epsrel=1e-10)[0] for ww,l,zz,i in zip(w.tolist(),L.tolist(),z.tolist(),I.tolist())],dtype=D)
    err=float(((b-ref).abs()/ref).max()); conv=float(((b-coarse).abs()/b).max())
    assert err<1e-6 and conv<1e-6 and torch.all(b<=infinite)
    # Illustrative thermal law G(T)=G0*(T/T0)^n, exact integrated balance.
    t0=.3
    tgrid=torch.cartesian_prod(*[torch.tensor(x,dtype=D) for x in ([10,50,150],[.1,1,3,10],[0,1,2,3])])
    p,g,n=tgrid.T; p=p*1e-6;g=g*1e-3
    temp=t0*(1+(n+1)*p/(g*t0))**(1/(n+1))
    recovered=g*t0/(n+1)*((temp/t0)**(n+1)-1)
    assert float((recovered-p).abs().max())<1e-12
    assert torch.all(temp<=t0+p/g+1e-12)
    # Electron magnetic dipole prefactor in frequency units, angular factor <=2.
    h=6.62607015e-34; muB=9.2740100783e-24; ge=2.0023
    distances=torch.tensor([1.88,2,2.38,2.5,4],dtype=D)
    dip=MU/(4*math.pi)*(ge*muB)**2/h/(distances*1e-6)**3
    return dict(id='CQ-BOUNDS01',torch=str(torch.__version__),scipy=scipy.__version__,magnetic_cases=len(grid),max_relative_quadrature_error=err,max_relative_grid_delta=conv,field_nT_range=[float(b.min()*1e9),float(b.max()*1e9)],finite_to_infinite_ratio_range=[float((b/infinite).min()),float((b/infinite).max())],magnetic_reference=[dict(width_um=float(row[0]),length_um=float(row[1]),depth_nm=float(row[2]),current_nA=float(row[3]),field_nT=float(bb*1e9),max_projection_shift_Hz=float(bb*28.024e9)) for row,bb in zip(grid,b) if row[0]==5 and row[1]==10 and row[3]==14.1],thermal_cases=len(tgrid),thermal_within_50mK=int((temp-t0<=.05+1e-12).sum()),thermal_temperature_K_range=[float(temp.min()),float(temp.max())],thermal_balance_max_W=float((recovered-p).abs().max()),dipole=[dict(distance_um=float(r),prefactor_Hz=float(j),angular_bound_Hz=float(2*j)) for r,j in zip(distances,dip)],limitations='Uniform finite rectangular sheet at centre, no return current, NV orientation or calibrated transport. Thermal conductance law and inputs assumed, no cooling curve or candidate-specific calibration. Dipole prefactor is not a gate fidelity or coherence model. No experimental validation or fabrication release.')
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
