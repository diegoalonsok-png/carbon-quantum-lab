import numpy as np,itertools,json
from pathlib import Path
P='IXZY'; G=['XZZXI','IXZZX','XIXZZ','ZXIXZ']; L=['XXXXX','ZZZZZ']
digits=(np.arange(1024)[:,None]>>(2*np.arange(5)))&3
def anti(g):
 v=np.array([P.index(x) for x in g]);return ((digits!=0)&(v!=0)&(digits!=v)).sum(1)%2
s=sum(anti(g)<<i for i,g in enumerate(G));l=anti(L[0])+2*anti(L[1]);w=(digits!=0).sum(1)
std=np.array([l[(s==i)&(w<=1)][0] for i in range(16)])
def fw(a):
 a=a.copy();h=1
 while h<len(a):
  v=a.reshape(-1,2*h);x=v[:,:h].copy();y=v[:,h:].copy();v[:,:h]=x+y;v[:,h:]=x-y;h*=2
 return a
def power(a,n):return fw(fw(a)**n)/len(a)
def conv(a,b):return fw(fw(a)*fw(b))/len(a)
def joint(a):return np.bincount(4*s+l,weights=a,minlength=64).reshape(16,4)
def block(T,c,k,reps):
 p=np.array([1.,0,0,0]);g=.5
 for x,z in [(.0002,.0001),(.0002,0),(0,.0001),(0,(1-np.exp(-15.5/T))/2)]:p=conv(p,np.array([1-x-z,x,z,0]))
 b=np.zeros(1024);b[0]=1-c
 for i in range(5):b[(2<<(2*i))^(2<<(2*((i+1)%5)))]+=c/5
 a=conv(np.prod(p[digits],axis=1),b);z=(1-np.exp(-8*reps/T))/2
 return conv(power(a,k),np.prod(np.array([1-z,0,z,0])[digits],axis=1))
# Track physical Pauli errors, not only logical class: wrong syndrome leaves residual syndrome.
# Perfect final decoding; repeated noisy syndrome bits are independent conditional on true syndrome.
rep=np.array([np.flatnonzero((s==i)&(l==j))[0] for i in range(16) for j in range(4)]).reshape(16,4)
def recovery(a,d,e):
 q=np.zeros(1024)
 for mask in range(16):
  h=mask.bit_count(); pr=e**h*(1-e)**(4-h)
  # true syndrome depends on accumulated state; recovery applied after block below
  yield pr,rep[np.arange(16)^mask,d[np.arange(16)^mask]]
def run(a,d,e,k,reps):
 r=np.zeros(1024);r[0]=1;idx=np.arange(1024);vals={};over=np.zeros(1024);over[0]=1-.0001*reps
 for j in (1,2,3):over[rep[0,j]]=.0001*reps/3
 trans=list(recovery(a,d,e)); af=fw(a);of=fw(over)
 for i in range(1,1000//k+1):
  v=fw(fw(r)*af)/1024;r=sum(pr*np.bincount(idx^corr[s],weights=v,minlength=1024) for pr,corr in trans);r=fw(fw(r)*of)/1024
  if i*k in (10,100,1000):
   assert abs(r.sum()-1)<1e-8 and r.min()>-1e-8
   vals[i*k]=float(r[l==std[s]].sum())
 return vals
rows=[]
for k,reps,c,e in itertools.product((1,2,5),(1,3),(.00001,.0001,.001),(.001,.01)):
 a=block(10000,c,k,reps);d=joint(block(10000,.0001,k,reps)).argmax(1);err=e if reps==1 else 3*e**2-2*e**3
 for mode,dec in [('standard',std),('adapted',d)]:
  rows.append(dict(k=k,reps=reps,c=c,e=e,mode=mode,F=run(a,dec,err,k,reps),elapsed_us=1000*(15.5+8*reps/k)))
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2))
for e in (.001,.01):
 for mode in ('standard','adapted'):
  print(max((r for r in rows if r['c']==.0001 and r['e']==e and r['mode']==mode),key=lambda r:r['F'][1000]))
