"""MODEL ONLY. Revisit original Angle-Notch scalar hypothesis on a four-NV spin-1 projection.
The notch-floor point is an illustrative construction, not a solid or FEM. Units MHz, nm, mT, us.
Signed actuation is a sensitivity proxy, not a calibrated piezo or chemical model.
"""
import itertools,json,math
import numpy as np
from scipy.linalg import expm
from scipy.constants import h,k
D0=52.07; D=2870.; gamma=28.024
axes=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
p=np.array([8.,-19.,0.]); a=7.5*axes[0]; v=np.array([20.,0,0]); pts=np.array([p,p+a,p+v,p+v+a])
# Equidistant floor-point candidate 12 nm from the two inner NVs. No wall clearance implied.
r=pts[2]-pts[1]; u=r/np.linalg.norm(r); z=np.array([0.,0.,1.]); z-=z@u*u;z/=np.linalg.norm(z)
floor=(pts[1]+pts[2])/2+z*np.sqrt(12**2-(r@r)/4)
s=np.linalg.norm(pts-floor,axis=1); shifts=5*14/30*np.exp(-s/15)
Sx=np.array([[0,1,0],[1,0,1],[0,1,0]],complex)/np.sqrt(2)
Sy=np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/np.sqrt(2); Sz=np.diag([1,0,-1]); S=[Sx,Sy,Sz]
spin=lambda n:sum(x*t for x,t in zip(n,S))
I=np.eye(16);i2=np.eye(2); X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);A=np.array([[0,1],[0,0]]);N=A.T@A
edges=list(itertools.combinations(range(4),2));bits=list(itertools.product([0,1],repeat=4))
def kron(a):
    out=a[0]
    for b in a[1:]:out=np.kron(out,b)
    return out
def emb(a,i):return kron([a if j==i else i2 for j in range(4)])
ZZ=[emb(Z,i) for i in range(4)]; NN=[emb(N,i) for i in range(4)]; AA=[emb(A,i) for i in range(4)]
def pair_embed(hp,a,b):
    out=np.zeros((16,16),complex)
    for i,u in enumerate(bits):
        for j,v in enumerate(bits):
            if all(u[q]==v[q] for q in range(4) if q not in (a,b)):out[i,j]=hp[2*u[a]+u[b],2*v[a]+v[b]]
    return out
def build(ax,B,df):
    fs=[];upper=[];vec=[];J=[];g=[];sw=[];dist=[];H=np.zeros((16,16),complex)
    for i,e in zip(ax,df):
        a=spin(axes[i]); ev,V=np.linalg.eigh((D+e)*(a@a)+gamma*spin(B));V=V[:,:2].copy();f=V[:,1].conj()@spin([1/np.sqrt(2),-1/np.sqrt(2),0])@V[:,0];V[:,1]*=np.exp(1j*np.angle(f));vec.append(V);fs.append(ev[1]-ev[0]);upper.append(ev[2]-ev[0])
    for a,b in edges:
        r=pts[b]-pts[a];d=np.linalg.norm(r);r/=d;dist.append(d);Q=np.kron(vec[a],vec[b]);hd=D0/d**3*(sum(np.kron(x,x) for x in S)-3*np.kron(spin(r),spin(r)));hp=Q.conj().T@hd@Q;hp*=np.equal.outer([0,1,1,2],[0,1,1,2]);H+=pair_embed(hp,a,b);J.append(float((hp[0,0]+hp[3,3]-hp[1,1]-hp[2,2]).real));g.append(abs(hp[1,2]));delta=fs[b]-fs[a]+(hp[1,1]-hp[2,2]).real;sw.append(4*g[-1]**2/(delta**2+4*g[-1]**2) if g[-1] else 0.)
    H+=sum((f-fs[0])*n for f,n in zip(fs,NN));assert np.max(abs(H-H.conj().T))<1e-12
    return np.array(fs),np.array(upper),np.array(J),g,sw,dist,H
P=np.array([1,1,-1,-1]);Q=np.array([1,-1,1,-1]);R=P*Q;neu=np.stack([P,P,Q,Q],1);br=np.stack([Q,P,P,R],1)
def corr(s):return [float(np.mean(s[:,a]*s[:,b])) for a,b in edges]
assert corr(neu)==[1,0,0,0,0,1] and corr(br)==[0,0,0,1,0,0]
def ch(U):return np.kron(U.conj(),U)
def diss(a):
    b=a.conj().T@a;return np.kron(a.conj(),a)-.5*(np.kron(I,b)+np.kron(b.T,I))
def eval_control(fs,J,H,T2):
    if min(abs(J[0]),abs(J[3]))<1e-9:return None
    t0=.5/abs(J[0]);tb=.5/abs(J[3]);pos=br.copy();pos[:,1]*=int(np.sign(J[3]));neg=pos.copy();neg[:,1]*=-1
    G=-2j*np.pi*(np.kron(I,H)-np.kron(H.T,I))
    if T2:
        for a,z,f in zip(AA,ZZ,fs):
            r=np.exp(-h*f*1e6/(k*300));down=1/5000/(1+r);G+=(1/T2-1/10000)/2*diss(z)+down*diss(a)+r*down*diss(a.T)
    def seq(t,s):
        E=expm(G*t/4) if T2 else ch(expm(-2j*np.pi*H*t/4));C=np.eye(256,dtype=complex)
        for row in s:
            U=ch(kron([X if z<0 else i2 for z in row]));C=U@E@U@C
        return C
    U0=expm(-2j*np.pi*t0*(J[0]*ZZ[0]@ZZ[1]+J[5]*ZZ[2]@ZZ[3])/4);Up=expm(-1j*np.pi/4*ZZ[1]@ZZ[2]);Um=Up.conj().T
    C0=seq(t0,neu);Cp=seq(tb,pos);Cm=seq(tb,neg);C=C0@Cm@Cp@C0
    fid=lambda C,U:float((np.vdot(ch(U),C).real+16)/272)
    tr=I.reshape(-1);err=float(np.max(abs(tr@C-tr)));choi=C.reshape(16,16,16,16,order='F').transpose(0,2,1,3).reshape(256,256,order='F');mineig=float(np.linalg.eigvalsh(choi).min());assert err<1e-8 and mineig>-1e-8
    return dict(T2_us=T2,t_bridge_us=tb,t_cycle_us=2*(t0+tb),F_neutral=fid(C0,U0),F_plus=fid(Cp,Up),F_minus=fid(Cm,Um),F_cycle=fid(C,U0@U0),trace_error=err,choi_min=mineig)
def main():
    rng=np.random.default_rng(20261204);theta=np.arccos(1/np.sqrt(3));t=rng.normal(theta,np.deg2rad(1),200000);d=np.maximum(rng.normal(20,.8,200000),2);j=1000*D0*(1-3*np.cos(t)**2)/d**3
    rows=[]
    for name,ax,B in [('parallel',(0,0,0,0),3*axes[0]),('mixed',(0,1,0,1),3*axes[0]),('four_families',(0,1,2,3),4*np.array([1,.5,.2])/np.linalg.norm([1,.5,.2]))]:
        for mode,df in [('zero',np.zeros(4)),('common',np.full(4,5*14/30*np.exp(-12/15))),('floor_plus',shifts),('floor_minus',-shifts)]:
            f,up,J,g,sw,dist,H=build(ax,B,df);rows.append(dict(family=name,mode=mode,axes=ax,B_mT=B.tolist(),axial_shift_MHz=df.tolist(),frequency_MHz=f.tolist(),upper_MHz=up.tolist(),min_gap_MHz=min(abs(f[a]-f[b]) for a,b in edges),J_kHz=(J*1000).tolist(),exchange_abs_kHz=(np.array(g)*1000).tolist(),isolated_pair_swap_max=sw,distances_nm=dist,control=[eval_control(f,J,H,T2) for T2 in (None,465.)]))
    print(json.dumps(dict(status='MODEL ONLY; original scalar hypotheses, illustrative floor point; no solid, FEM, actuator transfer, charge or chemistry calibration; ideal individually selective pulses',edges=edges,positions_nm=pts.tolist(),floor_nm=floor.tolist(),floor_distances_nm=s.tolist(),nominal_shift_MHz=5*14/30*np.exp(-12/15),nominal_T2_us=1/(1/2000+.2375/12**2),magic_deg=np.rad2deg(theta),single_parallel_bond_mc_abs_J_lt1=float(np.mean(abs(j)<1)),rows=rows),indent=2))
if __name__=='__main__':main()
