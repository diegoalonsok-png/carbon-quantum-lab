import math, json

def upper_zero(n, alpha=.05):
    return -math.expm1(math.log(alpha)/n)

def n_zero(target, alpha=.05):
    n=math.ceil(math.log(alpha)/math.log1p(-target))
    assert upper_zero(n,alpha)<=target<upper_zero(n-1,alpha)
    return n

rows=[]
for t2 in (250,500,750,1000,1250,1500,2000):
    w=-t2*math.log(.97)
    rows.append(dict(T2_us=t2,window_us=w,margin_us=w-30,passes=w>=30))
res=dict(scope='analytic sensitivity; no device data',min_T2_us=-30/math.log(.97),timing=rows,zero_failure=[dict(target=p,n=n_zero(p),upper=upper_zero(n_zero(p))) for p in (.01,.001,.0001,.00001)],archived_20000_upper=upper_zero(20000),common_mode=[dict(common=q,local=.0001,modules=50,job_error=q+(1-q)*(-math.expm1(50*math.log1p(-.0001)))) for q in (0,.0001,.001,.01)])
assert abs(res['min_T2_us']-984.923)<.01
print(json.dumps(res,indent=2))
