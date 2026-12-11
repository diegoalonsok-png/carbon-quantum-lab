#!/usr/bin/env python3
"""Exploratory CQL shell/neutron coupling test. Python 3 + NumPy.
Input: reference isotopes, not independent random samples or evaluated beta stability.
Smooth SEMF isobar mass minima; pairing/shell corrections omitted. No causality test.
"""
import csv, argparse, math
import numpy as np
AC, AA, DM = .711, 23.7, .782333

def be(z):
    """AME2020 total neutral electronic binding approximation, MeV."""
    return (14.4381*z**2.39+1.55468e-6*z**5.35)*1e-6

def db(z):
    return (14.4381*2.39*z**1.39+1.55468e-6*5.35*z**4.35)*1e-6

def root(fn, lo, hi):
    assert fn(lo)*fn(hi)<=0, (lo,hi)
    for _ in range(80):
        m=(lo+hi)/2
        if fn(lo)*fn(m)>0: lo=m
        else: hi=m
    return (lo+hi)/2

def zopt(a, electronic=False):
    curvature=8*AA/a+2*AC/a**(1/3)
    z0=(4*AA+AC/a**(1/3)+DM)/curvature
    if not electronic: return z0
    return root(lambda z:curvature*(z-z0)-db(z),0,a)

def aopt(z, electronic=False):
    return root(lambda a:zopt(a,electronic)-z,z,5*z)

def fit_cv(x,y,z):
    pred=np.empty_like(y)
    for test in np.array_split(np.arange(len(y)),10):
        train=np.setdiff1d(np.arange(len(y)),test)
        pred[test]=x[test]@np.linalg.lstsq(x[train],y[train],rcond=None)[0]
    return float(np.sqrt(np.mean((pred-y)**2)))

def analyze(src,out):
    rows=list(csv.DictReader(open(src)))
    result=[]
    for r in rows:
        z,a=int(r['Z']),int(r['A']); n=a-z
        z0,z1=zopt(a),zopt(a,True)
        a0,a1=aopt(z),aopt(z,True)
        result.append(dict(**r,N=n,neutron_excess=n-z,BE_MeV=be(z),Z_opt_no_e_binding=z0,Z_opt_with_e_binding=z1,delta_Z=z1-z0,A_opt_no_e_binding=a0,A_opt_with_e_binding=a1,residual_A=a-a0))
    with open(out,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=result[0]);w.writeheader();w.writerows(result)
    # Exclude H, whose liquid-drop approximation is inappropriate; no imputation.
    sample=[r for r in result if int(r['Z'])>=2 and r['shells']]
    z=np.array([int(r['Z']) for r in sample]); s=np.array([int(r['shells']) for r in sample]); y=np.array([r['residual_A'] for r in sample]); x=(z-52)/50
    base=np.column_stack([np.ones(len(z)),x,x*x,x*x*x])
    extended=np.column_stack([base,s]);
    df=np.column_stack([extended,[int(r['d_electrons'])/30 for r in sample],[int(r['f_electrons'])/28 for r in sample]])
    print('n',len(sample),'raw shell/excess Pearson',np.corrcoef(s,[r['neutron_excess'] for r in sample])[0,1])
    print('CV RMSE A: Z cubic',fit_cv(base,y,z),'plus shells',fit_cv(extended,y,z),'plus d/f',fit_cv(df,y,z))
    for subset in [result,[r for r in result if 2<=int(r['Z'])<=83 and int(r['Z']) not in (43,61)]]:
        print('physical RMSE N (n=',len(subset),')',*[math.sqrt(sum((int(r['A'])-r[k])**2 for r in subset)/len(subset)) for k in ['A_opt_no_e_binding','A_opt_with_e_binding']])
    for r in result:
        if int(r['Z']) in (6,26,79,82,92,118): print(r['symbol'],r['delta_Z'],r['A_opt_with_e_binding']-r['A_opt_no_e_binding'])
    print('max shift',max(r['delta_Z'] for r in result))
    assert len(result)==118 and len(sample)==102
    assert all(r['delta_Z']>0 for r in result)
    assert all(r['A_opt_with_e_binding']<r['A_opt_no_e_binding'] for r in result)
    assert abs(zopt(238,True)-zopt(238))<.1
    print('4 consistency checks passed')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',default='shell_input.csv');p.add_argument('--output',default='shell_results.csv');a=p.parse_args();analyze(a.input,a.output)
