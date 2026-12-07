import math,json
rows=[]
for T in (1000,10000):
 for n in (1,3,5,7,9):
  for c in (0,.001):
   q=c+(1-c)*sum(math.comb(n,k)*.01**k*.99**(n-k) for k in range(n//2+1,n+1))
   # hypothetical independent stage model; readout occurs after memory retrieval
   p=.999**3*math.exp(-10/T)*(.999**2 if T==10000 else 1)*(1-q)
   t=5+.707+10+5*n+2+(4 if T==10000 else 0)
   rows.append(dict(T_us=T,reads=n,common=c,success=p,all1000=p**1000,cycle_us=t,correct_per_second=p*1e6/t))
print(json.dumps(rows,indent=2))
