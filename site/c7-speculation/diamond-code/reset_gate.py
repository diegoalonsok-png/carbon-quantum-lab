"""R14 roadmap: reduced one-node optical reset gate. Model only, not measurements.
Reuse R15 nine electronic levels and nuclear density blocks, no coherent e-n transfer.
"""
import itertools,json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
import r15_optical as opt
rows=[]
for A,fac,p in itertools.product((.001,.01,.05),(1,5),(.1,.3,1,3)):
    L=opt.generator(p,A,A*fac,A,.2,1e6); D=opt.generator(0,A,A*fac,A,.2,1e6)
    for pulse in (.1,.3,1,3,5,10,15):
        M=expm(D*(20-pulse))@expm(L*pulse)@opt.F
        vals=opt.metrics(M,1); long=opt.metrics(M,100)
        rows.append(dict(A_MHz=A,Ae_factor=fac,relative_power=p,pulse_us=pulse,g0=vals['g0_joint'],Fent=vals['Fent'],Fent_aligned=vals['Fent_Z_aligned'],Fent100=long['Fent_Z_aligned']))
# Joint threshold on unconditional initialization and memory; phase alignment optimistic.
passed=[r for r in rows if r['g0']>.99 and r['Fent_aligned']>.99]
report=dict(status='MODEL ONLY TRL2',scenarios=len(rows),passed=len(passed),max_g0=max(rows,key=lambda r:r['g0']),best_memory=max(rows,key=lambda r:r['Fent_aligned']),best_memory_g0_90=max((r for r in rows if r['g0']>=.9),key=lambda r:r['Fent_aligned'],default=None),rows=rows,limits='R15 illustrative rates, 20 us cycle, nuclear T2=1 s, one nucleus, ideal electronic flip, axial and transverse conditional fields, no coherent transfer or photon detection, no physical calibration, phase alignment optimistic. Deterministic exact matrix exponential, no random seeds needed.')
Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2))
print(json.dumps({k:v for k,v in report.items() if k!='rows'},indent=2))
