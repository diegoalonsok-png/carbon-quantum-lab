import numpy as np,json
from track_fixed import setup_phase_fixed,models
from dynamic_fixed import propagate_lab

def metrics(U,e,T,idx,V):
    UI=np.exp(2j*np.pi*(e-e.mean())*T)[:,None]*U
    K=UI[np.ix_(idx,idx)]; d=len(idx)
    s=np.trace(K.conj().T@K).real
    return {'Favg':float((abs(np.trace(V.conj().T@K))**2+s)/(d*(d+1))), 'leakage':float(1-s/d)}

def run():
    rows=[]
    X=np.kron(np.array([[0,1],[1,0]]),np.eye(2)); V=np.eye(8,dtype=complex); V[4:,4:]=-1j*X
    for name,model in models.items():
        e,M,v=setup_phase_fixed(model); f=np.mean([abs(e[8]-e[10]),abs(e[9]-e[11])]); rate=np.mean([abs(M[8,10]),abs(M[9,11])])
        for B in [.5,2.]:
            for shape in ['rect','sin2']:
                T=min(5.,(1 if shape=='rect' else 2)/(2*B*rate)); vals=[]
                for dt in [.00025,.000125]:
                    U=propagate_lab(e,M,B,f,T,shape,dt)
                    vals.append({'dt_us':dt,'active':metrics(U,e,T,list(range(8,12)),-1j*X),'logical8':metrics(U,e,T,list(range(4,12)),V),'unitarity':float(np.max(abs(U.conj().T@U-np.eye(12))))})
                row=dict(material=name,B1_mT=B,shape=shape,T_us=T,carrier_MHz=f,refinement=vals); rows.append(row); print(name,B,shape,vals[-1],flush=True)
    return rows
if __name__=='__main__':
    with open('results.json','w') as f: json.dump({'status':'MODEL ONLY TRL2; hypothetical second nuclei; cross-sample PL6; no dissipation; fixed bare phase convention; target controlled -iX, no additional phase correction','rows':run()},f,indent=2)