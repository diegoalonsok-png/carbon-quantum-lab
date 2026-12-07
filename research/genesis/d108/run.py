import torch,json,math
from pathlib import Path
torch.manual_seed(6120648); torch.set_default_dtype(torch.float64)
# Effective exchange channel, receiver vacuum; hypothetical phase and detuning noise.
n=4096; d=torch.randn(n)*.2; ph=torch.randn(n)*.1; g=math.pi; t=.5
rows=[]
for label,ds,ps in [('baseline',1,1),('phase_lock',1,.1),('joint_lock',.1,.1)]:
 D=d*ds; P=ph*ps; w=torch.sqrt(g*g+D*D/4); a=g/w*torch.sin(w*t)*torch.exp(1j*P); f=(3+a.abs()**2+2*a.real)/6
 rows.append(dict(mode=label,mean=f.mean().item(),p05=torch.quantile(f,.05).item(),transfer=(a.abs()**2).mean().item()))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows))
