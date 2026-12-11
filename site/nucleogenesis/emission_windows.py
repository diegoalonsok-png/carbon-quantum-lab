"""Illustrative normalized ejection history; not a calibrated stellar yield model."""
import csv, math, sys
W=0.5 # Myr; hypothetical wind duration before collapse

def quantile_before_collapse(p,f,w=W):
    if not 0<=f<=1 or not 0<p<1 or w<=0: raise ValueError('invalid parameters')
    return -w*(1-p/f) if p<f else 0.

def rows():
    for f in (0,.02,.1,.5,.9,1):
        q5=quantile_before_collapse(.05,f); q95=quantile_before_collapse(.95,f)
        yield (f,1-f,q5,q95,q95-q5,-f*W/2)
if __name__=='__main__':
    data=list(rows());assert data[0][4]==0 and abs(data[-1][4]-.45)<1e-12
    w=csv.writer(sys.stdout,lineterminator='\n');w.writerow(('wind_fraction','impulse_fraction','t5_relative_Myr','t95_relative_Myr','delta_t90_Myr','mean_relative_Myr'));w.writerows(data)
    for t in (1,3,5):
        a=2**(-t/.717);b=2**(-t/2.62);print(t,a,b,b/a,file=sys.stderr)
