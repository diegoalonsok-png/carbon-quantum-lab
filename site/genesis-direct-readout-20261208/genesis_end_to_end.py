"""Synthetic end-to-end circuit + adaptive measurement + 50-node CPU reduction.
Effective gates, not physical pulse compilation. No hardware data. All error
rates and optical count parameters are hypothetical. No quantum advantage.
"""
import numpy as np
import json, csv
from pathlib import Path
from genesis_r56_integral import adaptive, cnot
from genesis_dual_laser_cycle import optical

P=optical(12,.15,.99,.999)
Q=1e-6; C=1e-7; TH=.9999; N=50; SHOTS=1000

def response(p=P,q=Q,c=C,threshold=TH):
    a=adaptive(p,q,threshold)
    M=np.zeros((4,5)); accept=a[:,:2].sum()
    for x in range(4):
        for y in range(4):
            e1=(x>>1)^(y>>1); e2=(x&1)^(y&1)
            s=(1+(1-2*c)**np.arange(len(a)))/2
            M[x,y]=np.sum(a[:,e1]*(s*a[:,e2].sum()+(1-s)*a[:,1-e2].sum()))
        M[x,4]=1-accept**2
    return M

def state(theta,init=5e-5,g1=5e-5,g2=1e-4,t=250e-6,T2=.1):
    rho=np.diag([np.prod([1-init if not (i>>k)&1 else init for k in range(3)]) for i in range(8)])
    u=np.array([[np.cos(theta/2),-np.sin(theta/2)],[np.sin(theta/2),np.cos(theta/2)]])
    for U,g in [(np.kron(u,np.eye(4)),g1),(cnot(0,2),g2),(cnot(2,1),g2),(cnot(0,2),g2)]:
        rho=(1-g)*(U@rho@U.T)+g*np.eye(8)/8
    r=np.trace(rho.reshape(4,2,4,2),axis1=1,axis2=3)
    f=np.exp(-t/T2); return f*r+(1-f)*np.diag(np.diag(r))

def main():
    out=Path(__file__).resolve().parent/'results';out.mkdir(exist_ok=True)
    M=response(); rng=np.random.default_rng(20261208); rows=[]
    assert np.allclose(M.sum(axis=1),1) and np.min(M)>=0
    assert np.allclose(response(.99,0,0,.98)[:,:4].diagonal(),.99**2)
    assert np.allclose(response(.5,0,0,.99)[:,4],1)
    r=state(np.pi/2); v=np.array([1,0,0,1])/np.sqrt(2)
    assert np.isclose(np.trace(r),1) and np.linalg.eigvalsh(r).min()>-1e-12
    assert np.isclose(v@state(np.pi/2,0,0,0,0,1)@v,1)
    for i,theta in enumerate(np.linspace(.1,np.pi-.1,N)):
        r=state(theta); probs=np.diag(r)@M; h=rng.multinomial(SHOTS,probs)
        ideal=np.cos(theta); exact=(probs[0]+probs[1]-probs[2]-probs[3])/(1-probs[4]); measured=(h[0]+h[1]-h[2]-h[3])/sum(h[:4]); rows.append([i+1,theta,*h,ideal,exact,measured])
    assert sum(sum(x[2:7]) for x in rows)==N*SHOTS
    assert all(sum(x[2:7])==SHOTS for x in rows)
    a=np.array(rows); weights=np.linspace(1,2,N);weights/=weights.sum()
    result=dict(status='MODEL ONLY',nodes=N,shots=N*SHOTS,accepted=int(a[:,2:6].sum()),rejected=int(a[:,6].sum()),bell_F_250us=float(v@state(np.pi/2)@v),readout_matrix=M.tolist(),all50_readout_correct=float(M[0,0]**50),required_node=.999**(1/50),weighted_ideal=float(weights@a[:,7]),weighted_model=float(weights@a[:,8]),weighted_sample=float(weights@a[:,9]),mean_absolute_sampling_error=float(np.mean(abs(a[:,9]-a[:,8]))),tests=7)
    (out/'end_to_end.json').write_text(json.dumps(result,indent=2)+'\n')
    with (out/'end_to_end_nodes.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['node','theta','00','01','10','11','reject','ideal_Z1','model_Z1_cond','sample_Z1_cond']);w.writerows(rows)
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
