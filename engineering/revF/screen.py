"""Reproduce CQ-LAYOUT-01 candidate screening; no physical viability claim."""
import itertools, torch
torch.set_default_dtype(torch.float64)
C=torch.tensor(list(itertools.product([.5,.75,1.],[14.,15.,16.],[9.,10.,11.])))
o,w,h=C.T
budget=.1
margins=torch.stack([o-budget-.5,(w-12)/2-budget-1,(h-7)/2-budget-1],dim=1)
ok=(margins>=-1e-12).all(1)
score=(w-15).abs()+(h-10).abs()+o
idx=torch.where(ok,score,torch.inf).argmin().item()
assert len(C)==27 and int(ok.sum())==8 and C[idx].tolist()==[.75,15.,10.]
print(dict(candidates=len(C),feasible=int(ok.sum()),selected=C[idx].tolist()))
