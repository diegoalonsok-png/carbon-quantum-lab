"""CQ-GEO02: geometric candidate screening, not a fabrication or physics model."""
import itertools, json, torch

def run():
    torch.set_num_threads(1)
    dtype=torch.float64
    # Assumed bounded per-coordinate placement error, not a measured sigma or yield.
    error=.06; edge_required=.20; spacing_required=1.50
    channels=[(10.,5.),(12.,12.)]; pitches=[1.5,2.,2.5,3.,4.]
    rows=[]
    for w,h in channels:
        for nx,ny,p in itertools.product(range(2,6),range(2,6),pitches):
            x=(torch.arange(nx,dtype=dtype)-(nx-1)/2)*p
            y=(torch.arange(ny,dtype=dtype)-(ny-1)/2)*p
            xy=torch.cartesian_prod(x,y)
            margin=float((torch.tensor([w,h],dtype=dtype)/2-xy.abs().amax(0)-error).min())
            delta=(xy[:,None,:]-xy[None,:,:]).abs()
            distance=torch.linalg.vector_norm((delta-2*error).clamp(min=0),dim=-1)
            distance.fill_diagonal_(float('inf'))
            spacing=float(distance.min())
            assert abs(margin-min((w-(nx-1)*p)/2,(h-(ny-1)*p)/2)+error)<1e-10
            assert abs(spacing-(p-2*error))<1e-10
            rows.append(dict(channel_um=[w,h],array=[nx,ny],pitch_um=p,sites=nx*ny,edge_margin_um=round(margin,9),min_spacing_um=round(spacing,9),passes=margin>=edge_required-1e-10 and spacing>=spacing_required-1e-10))
    fronts=[]
    for w,h in channels:
        valid=[r for r in rows if r['channel_um']==[w,h] and r['passes']]
        scores=torch.tensor([[r['sites'],r['edge_margin_um'],r['min_spacing_um']] for r in valid],dtype=dtype)
        dominates=(scores[:,None,:]>=scores[None,:,:]).all(-1)&(scores[:,None,:]>scores[None,:,:]).any(-1)
        front=[r for r,b in zip(valid,~dominates.any(0)) if bool(b)]
        fronts.append(dict(channel_um=[w,h],tested=sum(r['channel_um']==[w,h] for r in rows),passed=len(valid),max_sites=max(r['sites'] for r in valid),pareto=front))
    return dict(id='CQ-GEO02',date='2026-12-02',torch=str(torch.__version__),cases=len(rows),passed=sum(r['passes'] for r in rows),assumptions=dict(per_axis_error_bound_um=error,minimum_edge_margin_um=edge_required,minimum_pair_spacing_um=spacing_required),objectives=['maximize site count','maximize worst-case edge clearance','maximize worst-case pair spacing'],fronts=fronts,rows=rows,limitations='Centered rectangular point arrays, independent bounded coordinate errors. No implantation depth or conversion yield, optical or microwave crosstalk, charge transport, NV coherence, foundry DRC, or actual device validation. No physical design release.')
if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
