"""Ideal diamond lattice geometry; no experimental claims."""
import argparse, itertools, json, math
A=0.3567
BASIS=((0,0,0),(0,2,2),(2,0,2),(2,2,0),(1,1,1),(1,3,3),(3,1,3),(3,3,1))
def sites(n):
    return sorted({tuple(4*c[i]+b[i] for i in range(3)) for c in itertools.product(range(n),repeat=3) for b in BASIS})
def pair(a,b):
    r=[(b[i]-a[i])*A/4 for i in range(3)]
    d=math.sqrt(sum(x*x for x in r))
    z=sum(r)/math.sqrt(3)
    return dict(distance_nm=d,axial_nm=z,lateral_nm=math.sqrt(max(0,d*d-z*z)),angle_deg=math.degrees(math.acos(max(-1,min(1,z/d)))))
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--cells',type=int,default=3)
    args=parser.parse_args()
    if not 2<=args.cells<=20: parser.error('cells must be 2..20')
    s=set(sites(args.cells))
    nv=[(x,tuple(v+1 for v in x)) for x in sorted(s) if tuple(v+1 for v in x) in s]
    assert all(abs(pair(a,b)['distance_nm']-A*math.sqrt(3)/4)<1e-12 for a,b in nv)
    print(json.dumps(dict(model_only=True,temperature_K=300,lattice_constant_nm=A,coordinate_unit_nm=A/4,carbon_sites=len(s),oriented_NV_candidates=nv),indent=2))
if __name__=='__main__': main()
