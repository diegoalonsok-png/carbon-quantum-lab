"""CQ-REPRO-01: standalone numerical replication; no experimental validation."""
import numpy as np
import scipy
import json
from scipy.optimize import brentq
from scipy.integrate import quad

def spectrum(u, k):
    h=np.zeros((len(k),6,6)); h[:,range(6),range(6)]=[u/2,u/2,0,0,-u/2,-u/2]
    for i,j,v in [(0,1,.658*k),(2,3,.658*k),(4,5,.658*k),(1,2,.39),(3,4,.39)]: h[:,i,j]=h[:,j,i]=v
    return h

def gap(u):
    e=np.linalg.eigvalsh(spectrum(u,np.linspace(0,1.5,8001)))
    return 1000*(e[:,3].min()-e[:,2].max())

def polgap(u,kmax=3,n=1801):
    k=np.linspace(0,kmax,n); e,v=np.linalg.eigh(spectrum(u,k)); occ=1/(1+np.exp(np.clip(e/(8.617333262e-5*298),-700,700)))
    pol=4/(2*np.pi)*np.trapezoid(k*((np.sum(v[:,:2,:]**2,axis=1)-np.sum(v[:,4:,:]**2,axis=1))*occ).sum(1),k)
    return pol, 1000*(e[:,3].min()-e[:,2].max())

def hartree(u,eps):
    a=4*np.pi*1.439964*.335/eps
    x=brentq(lambda x:x-u-a*polgap(x)[0],0,u,xtol=1e-10)
    return x, polgap(x)[1]

def run():
    archive=[0,24.5405636384236,48.0737673525511,70.47897388216253,91.65426394570758,130.0142468275527,162.77609204840343]
    vals=[gap(u) for u in [0,.025,.05,.075,.1,.15,.2]]
    refs=[23.002593878621177,45.52158688688114,89.60465548757564]
    h=[hartree(u,2.5) for u in [.05,.1,.2]]
    mu=4*np.pi*1e-7; errors=[]
    for w in [.2e-6,1e-6,2e-6]:
        for i in [1e-6,10e-6,100e-6]:
            for z in [10e-9,20e-9,30e-9,50e-9,100e-9]:
                b=mu*i/(np.pi*w)*np.arctan(w/(2*z)); q=mu*i/(2*np.pi*w)*quad(lambda t:(z/w)/(t*t+(z/w)**2),-.5,.5,epsabs=1e-12)[0]; errors.append(abs(b-q)/abs(b))
    return dict(numpy=np.__version__,scipy=scipy.__version__,bands_meV=vals,bands_max_abs_delta_meV=max(abs(np.array(vals)-archive)),hartree=h,hartree_max_abs_delta_meV=max(abs(np.array(h)[:,1]-refs)),magnetic_cases=len(errors),magnetic_max_relative_error=max(errors))

if __name__=='__main__':
    result=run()
    assert result["bands_max_abs_delta_meV"]<1e-5
    assert result["hartree_max_abs_delta_meV"]<1e-5
    assert result["magnetic_max_relative_error"]<1e-9
    print(json.dumps(result,indent=2))
