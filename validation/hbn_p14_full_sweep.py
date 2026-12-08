from hbn_p14_parallel import *
from time import perf_counter
set_num_threads(4)
initial,A,B,ts,pa=setup(); pts=np.array([1,10,100,1000]); rows=[]; timings=[]
xy,ends=schedule(1.,'square',.1)
simulate(initial,A,B,xy,ends,.1,ts,.9,1701,2,np.array([1]))
for spacing in (1.,2.):
 for corr in (0.,.9):
  for shape in ('idle','square','gaussian'):
   xy,ends=schedule(spacing,shape,.1);t=perf_counter();out=simulate(initial,A,B,xy,ends,.1,ts,corr,1701,256,pts);elapsed=perf_counter()-t
   rr=summarize(out,pa,pts,spacing,shape,corr,.1,1701);rows+=rr;timings.append(dict(spacing=spacing,corr=corr,shape=shape,seconds=elapsed));print(spacing,corr,shape,elapsed,[(r['cycles'],r['bell_overlap'],r['negativity']) for r in rr],flush=True)
for shape in ('idle','square'):
 xy,ends=schedule(1.,shape,.05);out=simulate(initial,A,B,xy,ends,.05,ts,.9,1702,256,pts[:3]);rows+=summarize(out,pa,pts[:3],1.,shape,.9,.05,1702)
p=Path(__file__).parent
with (p/'hbn_p14_full_parallel.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(p/'hbn_p14_full_parallel.json').write_text(json.dumps(dict(torch=T.__version__,rows=rows,timings_seconds=timings,note='256 independently seeded trajectories per configuration; different seed from original; complete sweep, paired controls'),indent=2))
print('DONE',len(rows),sum(r['seconds'] for r in timings),flush=True)
