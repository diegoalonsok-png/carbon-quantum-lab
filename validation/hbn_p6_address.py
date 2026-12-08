"""HBN-P6: two-spin selective MW pulse, hypothetical MHz/us, no device validation.
Run with torch; CSV and JSON written next to this script. No optical model.
"""
import torch as T, math, itertools, csv, json
from pathlib import Path
T.set_num_threads(1)
d=T.complex128
I=T.eye(2,dtype=d); X=T.tensor([[0,1],[1,0]],dtype=d); Y=T.tensor([[0,-1j],[1j,0]],dtype=d); Z=T.diag(T.tensor([1,-1],dtype=d)); sm=T.tensor([[0,1],[0,0]],dtype=d)
k=lambda a,b:T.kron(a.contiguous(),b.contiguous()); I4=T.eye(4,dtype=d); XI,IX=k(X,I),k(I,X); ZI,IZ=k(Z,I),k(I,Z); ZZ=k(Z,Z); FF=k(X,X)+k(Y,Y)
def ham(r,delta,off=0):
 j=51.92/r**3 # MHz, B normal to pair plane
 return 2*math.pi*((off*ZI+delta*IZ)/2+j*(ZZ-FF/2)/4)
def diss(t1,t2):
 assert 0<t2<=2*t1
 out=T.zeros((16,16),dtype=d)
 for a,g in [(sm,1/(2*t1)),(sm.mH,1/(2*t1)),(Z,(1/t2-1/(2*t1))/2)]:
  for b in [k(a,I),k(I,a)]:
   c=b.mH@b; out+=g*(k(b.conj(),b)-.5*k(I4,c)-.5*k(c.T.contiguous(),I4))
 return out
def L(h): return -1j*(k(I4,h)-k(h.T.contiguous(),I4))
def calc(r,delta,R,t2,shape='rect',off=0,t1=100,steps=24,amp=1,phase_cal=None,detail=False):
 # R denotes mean pulse Rabi frequency; equal area pi, peak Gaussian ~2R.
 t=1/(2*R); h=ham(r,delta,off); drive=math.pi*(XI+IX)
 if shape=='rect': weights=T.ones(1,dtype=T.float64)
 else:
  x=(T.arange(steps,dtype=T.float64)+.5)/steps
  weights=T.exp(-.5*((x-.5)/.20)**2); weights/=weights.mean()
 dt=t/len(weights); D=diss(t1,t2); S=T.eye(16,dtype=d)
 for w in weights: S=T.matrix_exp((L(h+R*amp*w*drive)+D)*dt)@S
 # Known nominal spectator free precession is removed as a virtual frame update.
 V=k(I,T.matrix_exp(1j*math.pi*delta*t*Z)); S=k(V.conj(),V)@S
 target=XI; TS=k(target.conj(),target)
 def frame(a):
  v=k(I,T.matrix_exp(1j*a*Z/2)); return k(v.conj(),v)@S
 def fidelity(A): return (T.trace(TS.mH@A).real.item()+4)/20
 if phase_cal is None:
  f0,fp,fm=fidelity(frame(0)),fidelity(frame(math.pi/2)),fidelity(frame(-math.pi/2))
  c=(fp+fm)/2; phase_cal=math.atan2((fp-fm)/2,f0-c)
 S=frame(phase_cal);fav=fidelity(S)
 # worst population error over four computational-basis inputs; not worst process error
 target_err=[]; spectator_err=[]
 for i in range(4):
  rho=S[:,i+4*i].reshape(4,4).T; probs=rho.diag().real
  assert abs(probs.sum()-1)<1e-9 and T.linalg.eigvalsh(rho).min()>-1e-9
  target_err.append(sum(probs[o].item() for o in range(4) if o//2==i//2))
  spectator_err.append(sum(probs[o].item() for o in range(4) if o%2!=i%2))
 result=dict(Favg=fav,target_error=max(target_err),spectator_error=max(spectator_err),t_us=t,phase_cal=phase_cal)
 if detail:
  states=[T.tensor(v,dtype=d) for v in ([1,0],[0,1],[1,1],[1,-1],[1,1j],[1,-1j])]; states=[v/T.linalg.vector_norm(v) for v in states]
  errors=[]
  for a,b in itertools.product(states,states):
   v=k(a,b); rho=(S@T.outer(v,v.conj()).T.contiguous().flatten()).reshape(4,4).T
   P=k(I,T.outer(b,b.conj())); errors.append(1-T.trace(P@rho).real.item())
  result['spectator_six_state_max_error']=max(errors)
 return result
def main():
 rows=[]
 for r,delta,R,t2,shape in itertools.product([3,5],[10,20,40,80,160],[1,2,4,8,16],[1,10,38],['rect','gauss']):
  z=calc(r,delta,R,t2,shape);rows.append(dict(r=r,delta=delta,R=R,t2=t2,shape=shape,**z))
 best=[]
 for r,t2 in itertools.product([3,5],[1,10,38]):
  group=[z for z in rows if z['r']==r and z['t2']==t2]; valid=[z for z in group if z['spectator_error']<=.001]; b=max(valid or group,key=lambda z:z['Favg']);best.append(b)
 # robustness check at selected best point: fixed nominal virtual frame issue: delta variation is actual residual and cannot recalibrate.
 # use target offset and common amplitude errors only, plus shape convergence.
 b=best[2]; args=[b[x] for x in ['r','delta','R','t2','shape']]; phase=b['phase_cal']
 for z in best: z.update(calc(*[z[x] for x in ['r','delta','R','t2','shape']],phase_cal=z['phase_cal'],detail=True))
 stress=[dict(off=o,amp=a,**calc(*args,off=o,amp=a,steps=48,phase_cal=phase,detail=True)) for o,a in itertools.product([-.5,0,.5],[.98,1,1.02])]
 assert abs(calc(*args,steps=48)['Favg']-calc(*args,steps=96)['Favg'])<.0003
 # no coupling/large detuning/no noise limit and equal-frequency symmetry
 assert calc(1e6,160,2,1e8,t1=1e8)['Favg']>.9999
 z=calc(1e6,0,2,1e8,t1=1e8); assert z['spectator_error']>.999
 out=Path(__file__).parent
 with (out/'hbn_p6_sweep.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0])+['spectator_six_state_max_error']);w.writeheader();w.writerows(rows)
 result=dict(torch=T.__version__,n=len(rows),best=best,stress=stress,checks='3 explicit checks + basis-state trace/positivity checks')
 (out/'hbn_p6_results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':main()
