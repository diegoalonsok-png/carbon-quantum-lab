"""Voxel Q1 elastic FEM for the SAME illustrative solid as c7_geometry.
Bulk cubic elasticity, GPa/nm. Mesh-staircase, no residual strain, traction is a test.
"""
import itertools
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import cg
import c7_geometry as geom
from c7_spin_strain import C11,C12,C44
OFF=np.array(list(itertools.product([0,1],repeat=3)))
C=np.zeros((6,6)); C[:3,:3]=C12; np.fill_diagonal(C[:3,:3],C11); C[3:,3:]=np.eye(3)*C44

def Bmat(s,h):
    d=np.array([[(2*o[j]-1)*np.prod([s[k] if o[k] else 1-s[k] for k in range(3) if k!=j])/h for j in range(3)] for o in OFF])
    B=np.zeros((6,24))
    for i,(x,y,z) in enumerate(d):
        B[:,3*i:3*i+3]=[[x,0,0],[0,y,0],[0,0,z],[0,z,y],[z,0,x],[y,x,0]]
    return B

def solve(h,depth,traction=.1):
    xyz,_,mask=geom.grid(h,depth); idx=np.argwhere(mask.numpy()); shape=np.array(mask.shape)+1
    corners=idx[:,None,:]+OFF; nodes=np.ravel_multi_index(corners.transpose(2,0,1),shape); used=np.unique(nodes)
    loc=np.searchsorted(used,nodes); dof=(3*loc[...,None]+np.arange(3)).reshape(-1,24)
    coord=np.array(np.unravel_index(used,shape)).T*h+np.array([a for a,b in geom.BOUNDS]); nd=3*len(used)
    gauss=[(1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2]
    ke=sum(Bmat(s,h).T@C@Bmat(s,h) for s in itertools.product(gauss,repeat=3))*h**3/8
    # Independent affine patch / rigid translation check.
    a=np.array([[.001,.002,-.001],[.002,.003,0],[-.001,0,-.002]])
    expected=np.array([a[0,0],a[1,1],a[2,2],2*a[1,2],2*a[0,2],2*a[0,1]])
    assert np.max(abs(Bmat([.5]*3,h)@((OFF*h)@a.T).ravel()-expected))<1e-14
    assert np.max(abs(ke@np.tile([1.,2.,3.],8)))<1e-9
    rr=np.repeat(dof,24,axis=1).ravel(); cc=np.tile(dof,(1,24)).ravel(); vv=np.tile(ke.ravel(),len(dof));K=coo_matrix((vv,(rr,cc)),shape=(nd,nd)).tocsr();del rr,cc,vv
    F=np.zeros(nd); face=loc[idx[:,0]==0][:,OFF[:,0]==0]; np.add.at(F,3*face.ravel(),traction*h*h/4)
    free=np.flatnonzero(np.repeat(coord[:,0]<geom.BOUNDS[0][1],3)); A=K[free][:,free]; f=F[free]; u=np.zeros(nd)
    if traction:
        x,info=cg(A,f,M=diags(1/A.diagonal()),rtol=1e-10,atol=0,maxiter=5000); assert info==0,info;u[free]=x
    res=K@u-F; err=float(np.linalg.norm(res[free])/max(np.linalg.norm(f),1e-30)); assert err<1e-8
    reaction=res.reshape(-1,3).sum(0); assert np.linalg.norm(reaction+F.reshape(-1,3).sum(0))<1e-6*max(1,abs(F.sum()))
    e=u[dof]@Bmat([.5]*3,h).T;centers=xyz.numpy()[mask.numpy()]; out=[]; counts=[]
    for p in geom.POINTS.numpy():
        keep=np.linalg.norm(centers-p,axis=1)<=5.;assert np.any(keep);counts.append(int(keep.sum()));a,b,c,d,e1,f1=e[keep].mean(0);out.append([[a,f1/2,e1/2],[f1/2,b,d/2],[e1/2,d/2,c]])
    return np.array(out),dict(mesh_nm=h,cells=len(idx),nodes=len(used),strain_sampling_radius_nm=5.,sample_counts=counts,relative_residual=err,force_GPa_nm2=float(F.sum()),work=float(F@u),traction_GPa=traction)
