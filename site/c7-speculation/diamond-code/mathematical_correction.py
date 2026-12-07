import math,json
rows=[]
for p in (.01,.02):
 for n in (1,3,5,7,9):
  q=sum(math.comb(n,k)*p**k*(1-p)**(n-k) for k in range(n//2+1,n+1))
  for common in (0,.0001,.001):
   e=common+(1-common)*q
   rows.append(dict(p=p,n=n,common=common,error=e,success1000=(1-e)**1000))
print(json.dumps(rows,indent=2))
