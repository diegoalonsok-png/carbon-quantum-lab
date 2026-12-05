"""C7 Track B: shared 3D geometry, conditional vacancy diffusion, geometry-to-spin.
MODEL ONLY. Dimensions in nm; coordinates X=[100] depth, Y=[010], Z=[001].
An illustrative branching solid, NOT a reconstruction of a qualified C7 CAD/EBIE profile.
"""
import math,json
from pathlib import Path
import torch as T
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
T.set_num_threads(1);T.set_default_dtype(T.float64)
R=30.; WIDTH=14.; BRANCH_OFFSET=18.; MERGE_DEPTH=36.; LENGTH=24.
BOUNDS=((0.,48.),(-48.,48.),(-32.,32.))
AX=T.tensor([[1.,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/math.sqrt(3)
P0=T.tensor([8.,-19.,0.]); POINTS=T.stack([P0,P0+7.5*AX[0],P0+T.tensor([20.,0,0]),P0+T.tensor([20.,0,0])+7.5*AX[0]])

def masks(xyz,depth):
    x,y,z=xyz.unbind(-1)
    offset=BRANCH_OFFSET*T.clamp(1-x/MERGE_DEPTH,min=0.)
    body=((y-offset)**2+z*z<=R*R)|((y+offset)**2+z*z<=R*R)
    # Finite semi-ellipsoid open at the surface: uncalibrated trial EBIE shape.
    cut=((x/depth)**2+(2*y/WIDTH)**2+(2*z/LENGTH)**2<1) if depth else T.zeros_like(body)
    return body,body&~cut

def grid(h,depth):
    for a,b in BOUNDS: assert abs((b-a)/h-round((b-a)/h))<1e-10
    coords=[T.arange(a+h/2,b,h) for a,b in BOUNDS]
    xyz=T.stack(T.meshgrid(*coords,indexing='ij'),dim=-1)
    body,solid=masks(xyz,depth)
    assert T.all(masks(POINTS,depth)[1])
    return xyz,body,solid

def source(xyz,body):
    # Conditional initial vacancy; arbitrary Gaussian + slab, not transport or yield.
    x,y,z=xyz.unbind(-1)
    v=T.exp(-((y+10)**2+z*z)/8-x/12000)*((x>=8)&(x<16))*(y<-7)*body
    assert float(v.sum())>0
    return v/v.sum()

def edges(solid,body):
    out=[]
    for ax in range(3):
        for sign in (-1,1):
            other=T.roll(solid,-sign,ax); orig=T.roll(body,-sign,ax)
            valid=T.ones_like(solid); sl=[slice(None)]*3;sl[ax]=-1 if sign==1 else 0;valid[tuple(sl)]=False
            out.append((ax,sign,solid&other&valid,solid&orig&~other&valid))
    return out

def diffuse(h,depth,sink,exposure=64.,step_factor=.12):
    xyz,body,solid=grid(h,depth);initial=source(xyz,body)
    removed=float(initial[~solid].sum());v=initial*solid;v/=v.sum()
    # Outer surfaces reflecting. Only new notch faces optionally absorbing.
    ed=edges(solid,body);n=max(1,math.ceil(exposure/(h*h*step_factor)));a=exposure/(n*h*h)
    assert a*(6+6*sink)<=1 or a<=1/(6*max(1,sink)) # actual exit <=6 max(1,sink)
    lost=0.
    for _ in range(n):
        dv=T.zeros_like(v)
        for ax,sign,conn,wall in ed:
            dv+=conn*(T.roll(v,-sign,ax)-v)
            if sink:
                q=sink*wall*v;dv-=q;lost+=a*float(q.sum())
        v+=a*dv
    survival=float(v.sum());cross=float(v[xyz[...,1]>0].sum())
    assert abs(survival+lost-1)<1e-9 and float(v.min())>=-1e-12
    near=[float(v[((xyz-p)**2).sum(-1)<=4**2].sum()) for p in POINTS]
    return dict(mesh_nm=h,notch_depth_nm=depth,sink_factor=sink,Dt_nm2=exposure,solid_cells=int(solid.sum()),removed_volume_nm3=float((body&~solid).sum())*h**3,source_removed_by_etch=float(removed),survival=survival,opposite_half_mass=cross,opposite_given_survival=cross/survival,site_neighborhood_mass=near),v

def reference(h,depth,sink,exposure=64.):
    xyz,body,solid=grid(h,depth);v=source(xyz,body)*solid;v/=v.sum()
    ids=np.full(solid.shape,-1);mask=solid.numpy();ids[mask]=np.arange(int(solid.sum()));rr=[];cc=[];vv=[];diag=np.zeros(int(solid.sum()))
    for ax,sign,conn,wall in edges(solid,body):
        idx=ids[conn.numpy()];dst=np.roll(ids,-sign,axis=ax)[conn.numpy()]
        rr.extend(dst);cc.extend(idx);vv.extend(np.ones(len(idx)));diag[idx]-=1
        diag[ids[wall.numpy()]]-=sink
    rr.extend(range(len(diag)));cc.extend(range(len(diag)));vv.extend(diag)
    G=coo_matrix((vv,(rr,cc)),shape=(len(diag),len(diag))).tocsr()/h**2
    p=expm_multiply(G*exposure,v.numpy()[mask]);out=np.zeros(mask.shape);out[mask]=p
    return T.from_numpy(out)

def dipolar_matrix(axes):
    r=POINTS[None,:,:]-POINTS[:,None,:];dist=r.norm(dim=-1);safe=dist+T.eye(4);u=r/safe[...,None]
    j=52.07*(axes@axes.T-3*T.einsum('ik,ijk->ij',axes,u)*T.einsum('jk,ijk->ij',axes,u))/safe**3
    j.fill_diagonal_(0);return j

