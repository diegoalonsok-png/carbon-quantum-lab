"""Conditional dimensionless reaction-diffusion on v0.4 geometry. MODEL only."""
import math,json
import torch as T
import numpy as np
from scipy.integrate import solve_ivp
import c7_geometry as g
L=8.
def capture(v,n,dt):
    a=T.minimum(v,n);b=T.maximum(v,n);d=b-a
    q=T.where(d>1e-10,-T.expm1(-d*dt)/T.where(d>1e-10,d,1.),T.full_like(d,dt))
    return T.minimum(a,a*b*q/(1+a*q))
def react(v,n,nv,v2,dt,a,b):
    x=capture(v,n,a*dt/2);v=v-x;n=n-x;nv=nv+x
    y=v*(2*b*dt*v)/(1+2*b*dt*v)/2;v=v-2*y;v2=v2+y
    x=capture(v,n,a*dt/2);return v-x,n-x,nv+x,v2
def run(h,depth,sink,da1,da2,step_factor=.075):
    xyz,body,solid=g.grid(h,depth);cell=(h/L)**3
    pre=g.source(xyz,body)/cell;v=pre*solid;removed=float(pre[~solid].sum()*cell)
    n=sum(T.exp(-((xyz-p)**2).sum(-1)/8.) for p in g.POINTS)*solid
    nv=T.zeros_like(v);v2=T.zeros_like(v);N0=float(n.sum()*cell);V0=float(v.sum()*cell)
    ed=g.edges(solid,body);steps=math.ceil((L/h)**2/step_factor);dt=1/steps;alpha=dt*(L/h)**2
    assert alpha*6*max(1,sink)<=1
    walls=sum(w.to(T.float64) for _,_,_,w in ed);loss=0.;errV=errN=0.;minval=0.
    for _ in range(steps):
        v,n,nv,v2=react(v,n,nv,v2,dt/2,da1,da2);dv=-sink*walls*v
        for ax,sign,conn,_ in ed:dv+=conn*(T.roll(v,-sign,ax)-v)
        loss+=float((sink*walls*v).sum()*cell*alpha);v=v+alpha*dv
        v,n,nv,v2=react(v,n,nv,v2,dt/2,da1,da2)
        errV=max(errV,abs(float((v+nv+2*v2).sum()*cell)+loss-V0));errN=max(errN,abs(float((n+nv).sum()*cell)-N0));minval=min(minval,*(float(z.min()) for z in (v,n,nv,v2)))
        assert errV<1e-9 and errN<1e-9 and minval>=-1e-12
    vals=[float(z.sum()*cell) for z in (v,n,nv,v2)]
    near=[float(nv[((xyz-p)**2).sum(-1)<=3.5**2].sum()*cell) for p in g.POINTS]
    return dict(mesh_nm=h,depth_nm=depth,sink=sink,Da_capture=da1,Da_divacancy=da2,steps=steps,alpha=alpha,V_initial=V0,N_initial=N0,V_removed_by_etch=removed,V=vals[0],N=vals[1],NV=vals[2],V2=vals[3],V_boundary_loss=loss,NV_fraction_of_initial_V=vals[2]/V0,divacancy_V_fraction=2*vals[3]/V0,site_NV_mass=near,mass_error_V=errV,mass_error_N=errN,min_concentration=minval)
def local_check():
    v,n=T.tensor([1.,2.,.1]),T.tensor([1.,.5,3.]);nv=T.zeros_like(v);v2=T.zeros_like(v)
    for _ in range(200):v,n,nv,v2=react(v,n,nv,v2,.005,1.,2.)
    def rhs(t,x):
        a,b,c,d=x.reshape(4,3);r=a*b;s=2*a*a;return np.stack([-r-2*s,-r,r,s]).ravel()
    ref=solve_ivp(rhs,(0,1),np.array([[1.,2.,.1],[1.,.5,3.],[0,0,0],[0,0,0]]).ravel(),rtol=1e-12,atol=1e-14).y[:,-1]
    err=float(np.max(np.abs(T.stack([v,n,nv,v2]).numpy().ravel()-ref)));assert err<2e-5;return err
def main():
    cases=[(0.,0.),(24.,0.),(24.,2.)];rows=[]
    for depth,sink in cases:
        for a,b in [(0.,0.),(.1,.1),(1.,.1),(1.,1.),(10.,1.),(1.,10.)]:rows.append(run(2.,depth,sink,a,b))
    spatial=[run(4.,d,s,1.,1.) for d,s in cases]
    temporal=[run(2.,d,s,1.,1.,.0375) for d,s in cases]
    ref=[]
    for r in [r for r in rows if r['Da_capture']==0]:
        p=g.reference(2.,r['depth_nm'],r['sink']);err=abs(float(p.sum())*r['V_initial']-r['V']);assert err<.003;ref.append(err)
    print(json.dumps(dict(status='MODEL ONLY; NV is structural complex, not NV- charge or yield',L_nm=L,Dt_nm2=64.,tau=1.,Da_definition='k_cap*c_ref*L^2/D and k_div*c_ref*L^2/D; common unspecified concentration scale c_ref',unknown=['c_ref','D(T)','annealing time','k_cap','k_div','nitrogen distribution','charge state','surface rates','EBIE profile','beam transport'],source='v0.4 conditional slab Gaussian normalized before etch; four hypothetical nitrogen Gaussians sigma=2 nm, unit peak each',rows=rows,spatial=spatial,temporal=temporal,zero_reaction_survival_error=ref,local_reaction_scipy_max_error=local_check()),indent=2))
if __name__=='__main__':main()
