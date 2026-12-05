"""Adapter from 3D FEM strain and candidate positions to the existing two-NV engine.
Udvarhelyi et al. PRB 98, 075201 (2018), Eq. 3 and Table I; illustrative bulk parameters.
"""
import numpy as np
import torch as T
import c7_integrated as q
import c7_vector_odmr as odmr
AXES=odmr.axes
H41,H43,H25,H26,H15,H16=-6420.,2300.,-2600.,-2830.,5700.,19660.
C11,C12,C44=1076.,125.,576.

def strain_hamiltonian(e,axis):
    # For four families use proper diagonal 180-degree crystal rotations of the [111] frame.
    n=AXES[axis];sign=n*np.sqrt(3);ey=sign*T.tensor([1.,-1,0])/np.sqrt(2);ex=T.linalg.cross(ey,n);R=T.stack([ex,ey,n]);E=R@T.as_tensor(e)@R.T
    sx,sy,sz=[q.spin(v) for v in R];xx,yy,zz=E.diagonal();xz,yz,xy=E[0,2],E[1,2],E[0,1]
    ac=lambda a,b:a@b+b@a
    H=(H41*(xx+yy)+H43*zz)*(sz@sz)+.5*(H26*xz-.5*H25*(xx-yy))*ac(sx,sz)+.5*(H26*yz+H25*xy)*ac(sy,sz)+.5*(H16*xz-.5*H15*(xx-yy))*(sy@sy-sx@sx)+.5*(H16*yz+H15*xy)*ac(sx,sy)
    assert float((H-H.mH).abs().max())<1e-10
    return H

def pair(eps,mixed,positions):
    # Reuse the projected Hamiltonian and channel convention of c7_integrated; replace scalar shift by tensor.
    n=AXES[0]; perp=T.tensor([1.,-1,0])/np.sqrt(2);b=3*n; points=np.asarray(positions); r=T.as_tensor(points[1]-points[0]);d=float(r.norm());rh=r/d
    ps=[];f=[];amp=[]; third=[]
    for e,i in zip(eps,[0,1 if mixed else 0]):
        na=q.spin(AXES[i]); H=q.D*na@na+q.gamma*q.spin(b)+strain_hamiltonian(e,i);v,U=T.linalg.eigh(H);V=U[:,:2].clone();z=V[:,1].conj()@q.spin(perp)@V[:,0];V[:,1]*=T.exp(1j*T.angle(z));ps.append(V);f.append(float(v[1]-v[0]));amp.append(float(abs(z)));third.append(float(v[2]-v[0]))
    P=q.K(*ps);dip=q.D0/d**3*sum(q.K(q.S[i],q.S[i])-3*q.K(q.S[i],q.spin(rh))*rh[i] for i in range(3));hp=P.mH@dip@P;count=T.tensor([0,1,1,2]);Hsec=hp*(count[:,None]==count[None,:]);J=float((hp[0,0]+hp[3,3]-hp[1,1]-hp[2,2]).real);g=complex(hp[1,2]);delta=f[1]-f[0]+float((hp[1,1]-hp[2,2]).real)
    model=dict(f=f,amp=amp,J=J,g=g,Hsec=Hsec)
    result=q.gate(model,.2,'echo','rect',solver='scipy'); check=q.gate(model,.2,'echo','rect',solver='cptp',step=.0000625)
    err=abs(result['F_avg']-check['F_avg']);assert err<2e-5 and check['choi_min']>=-1e-10
    return dict(frequencies_MHz=f,third_transition_MHz=third,J_kHz=1000*J,exchange_kHz=1000*abs(g),max_idle_swap=4*abs(g)**2/(delta**2+4*abs(g)**2) if abs(g)>0 else 0,adaptive_delta=err,**check)

