#!/usr/bin/env python3
"""Descriptive analysis of selected published stellar models; not a stellar evolution solver.
Lifetimes: Bennett et al. 2012 Table 4 ST; yields: Ritter et al. 2018 Table 12.
The two datasets have different model assumptions; do not combine them as one star.
"""
import csv, math, json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def read(name):
    with (ROOT/name).open() as f:return list(csv.DictReader(f))
def fit(x,y):
    x=list(map(math.log10,x)); y=list(map(math.log10,y))
    xm=sum(x)/len(x);ym=sum(y)/len(y)
    b=sum((a-xm)*(c-ym) for a,c in zip(x,y))/sum((a-xm)**2 for a in x)
    a=ym-b*xm
    r2=1-sum((c-a-b*d)**2 for d,c in zip(x,y))/sum((c-ym)**2 for c in y)
    return dict(coefficient_year=10**a,exponent=b,r2_log=r2,n=len(x))
if __name__=='__main__':
    t=read('stellar_phase_times.csv');y=read('stellar_ejecta_sample.csv')
    x=[float(r['initial_mass_Msun']) for r in t]
    fits={k:fit(x,[float(r[k]) for r in t]) for k in ('H_year','C_year','total_year')}
    r25=t[2]; ratios={'H_to_Si_duration_25':float(r25['H_year'])/float(r25['Si_year']),'C_duration_25_CU_over_ST':22960/float(r25['C_year']),'O_ejecta_25_over_20':float(y[-1]['O_Msun'])/float(y[-2]['O_Msun']),'C_N_wind_2':float(y[0]['C_Msun'])/float(y[0]['N_Msun']),'C_N_wind_4':float(y[1]['C_Msun'])/float(y[1]['N_Msun'])}
    assert fits['H_year']['exponent']<0 and ratios['O_ejecta_25_over_20']<1
    print(json.dumps(dict(fits=fits,ratios=ratios),indent=2))
