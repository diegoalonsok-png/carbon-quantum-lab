"""CQ-C4-01: virtual sp2-channel prototypes; uncalibrated scenario model."""
import itertools, math, json, csv, pathlib
import torch as t
D=t.float64;t.set_num_threads(1)
# dimensions in um, except NV clearance in nm. Return runs in same plane.
P=[('C4-A',2,.2,.2,50,2),('C4-B',2,.5,.2,100,3),('C4-C',2,.2,.1,150,2)]
# hypothetical percolation threshold, conductivity exponent, full sp2 resistivity (ohm cm),
# series contact resistance, excess dephasing at 20 nm (s^-1)
S=[(.30,1.6,.0028,5e4,2e3),(.50,2,.02,1e5,2e4),(.70,2.4,.1,3e5,1e5)]

def field(L,w,h,d,ret,n=128):
    # finite rectangular uniform forward and opposite return segments, no end connections.
    u=(t.arange(n,dtype=D)+.5)/n;x=w*(u[:,None]-.5);z=d+h*u[None,:]
    def wire(x):
        r2=x*x+z*z;fac=1e-7*L/(r2*t.sqrt((L/2)**2+r2));return t.stack([(fac*z).mean(),(-fac*x).mean()])
    v=wire(x)-wire(x+ret)
    # minimum absolute projection onto four tetrahedral axes, assuming plane x-z.
    return float(t.minimum((v[0]+v[1]).abs(),(v[0]-v[1]).abs())/math.sqrt(3))

def run():
    rows=[];err=0
    for name,L,w,h,d,ret in P:
        B=field(L*1e-6,w*1e-6,h*1e-6,d*1e-9,ret*1e-6,256)
        err=max(err,abs(B-field(L*1e-6,w*1e-6,h*1e-6,d*1e-9,ret*1e-6))/B)
        for T,frac,j in itertools.product([.3,77.,300.],[0.,.25,.5,.65,.8,.9,1.],range(3)):
            pc,k,rho,rc,noise=S[j]; bare={.3:186,77.:150,300.:100}[T]*1e-6
            # phenomenological conductivity mixture; sp2 temperature dependence is uncalibrated.
            f=max(0,(frac-pc)/(1-pc));sig=1e-10+(1/(rho*.01))*f**k
            R=L*1e-6/(sig*w*h*1e-12)+rc;I=min(100e-9,.01/R)
            T2=1/(1/bare+noise*frac*(20/d)**2)
            dead=1e-5;tau=(T2-2*dead+math.sqrt((2*dead-T2)**2+16*T2*dead))/4
            eta=math.sqrt(tau+dead)*math.exp(tau/T2)/(2*math.pi*28.024e9*(2/math.pi)*tau*.1*math.sqrt(8.3))
            snr=B*I/eta
            rows.append(dict(prototype=name,T_K=T,sp2_fraction=frac,scenario=j,I_nA=I*1e9,T2_us=T2*1e6,eta_nT_sqrtHz=eta*1e9,field_nT=B*I*1e9,time_SNR5_s=(5/snr)**2,joule_pW=I**2*R*1e12))
    assert len(rows)==189 and err<1e-4 and all(r['joule_pW']<=1000.00001 for r in rows)
    best=[]
    for name,*_ in P:
        for T in [.3,77.,300.]:
            a=[r for r in rows if r['prototype']==name and r['T_K']==T];f=min([0.,.25,.5,.65,.8,.9,1.],key=lambda f:max(r['time_SNR5_s'] for r in a if r['sp2_fraction']==f));best.append(max([r for r in a if r['sp2_fraction']==f],key=lambda r:r['time_SNR5_s']))
    return dict(id='CQ-C4-01',torch=str(t.__version__),cases=len(rows),geometry=P,scenario_parameters=S,grid_relative_delta=err,best_worst=best,limitations='Virtual prototypes only. Uncalibrated scalar percolation law and noise priors; no atomistic crystal transformation, actual graphitic fraction or manufacturing validation. Resistivity assumed temperature independent; T2 priors temperature dependent. Two straight current segments only, no closure leads. AC echo, 8.3 detected photons, 10% contrast, 10 us overhead. No gates, optical losses, NV charge or thermal boundary solved.'),rows
if __name__=='__main__':
    r,rows=run();p=pathlib.Path(__file__).parent;(p/'summary.json').write_text(json.dumps(r,indent=2)+'\n')
    with (p/'scenarios.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(json.dumps(r,indent=2))
