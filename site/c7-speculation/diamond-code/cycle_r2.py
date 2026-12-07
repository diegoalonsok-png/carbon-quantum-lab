import json, math
rows=[]
for protected in (False,True):
 for n in (1,10,100,1000):
  stages={'init':.999,'gate':.999,'memory':math.exp(-10/(10000 if protected else 1000)),'transfer':.999**2 if protected else 1.,'read':.99,'reset':.999}
  p=math.prod(stages.values()); t=5+.707+10+5+2+(4 if protected else 0)
  rows.append(dict(protected=protected,cycles=n,stage_success=stages,cycle_success=p,all_success=p**n,expected_success=n*p,total_us=n*t))
print(json.dumps(rows,indent=2))
