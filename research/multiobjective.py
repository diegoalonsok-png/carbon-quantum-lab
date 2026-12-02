"""CQ-MULTI01: conditional screening of archived component results, not coupled physics."""
import argparse, hashlib, json
from pathlib import Path
import torch

def run(geo, gate, opt):
    torch.set_num_threads(1)
    candidates=[]
    for g in geo['rows']:
        if not g['passes']: continue
        for e in gate['rows']:
            for name,o in zip(('reference','SIL','nanopillar'),opt['optical_reference'],strict=True):
                candidates.append(dict(channel_um=g['channel_um'],array=g['array'],pitch_um=g['pitch_um'],sites=g['sites'],edge_margin_um=g['edge_margin_um'],min_spacing_um=g['min_spacing_um'],hbn_pair_nm=e['thickness_nm'],gate_error_v_nm=e['optimized_worst_v_nm'],hbn_pair_total_nm=sum(e['thickness_nm']),optical=name,reading_pairs=o['pairs_snr10']))
    fronts=[]
    for channel in ([10,5],[12,12]):
        for optical in ('reference','SIL','nanopillar'):
            c=[r for r in candidates if r['channel_um']==channel and r['optical']==optical]
            # Do not compare optical fabrication choices using invented complexity scores.
            x=torch.tensor([[r['sites'],r['edge_margin_um'],r['min_spacing_um'],-r['gate_error_v_nm'],-r['hbn_pair_total_nm']] for r in c],dtype=torch.float64)
            dom=(x[:,None,:]>=x[None,:,:]).all(-1)&(x[:,None,:]>x[None,:,:]).any(-1)
            front=[r for r,k in zip(c,~dom.any(0)) if bool(k)]
            ref=[i for i,a in enumerate(x.tolist()) if not any(all(v>=w for v,w in zip(b,a)) and any(v>w for v,w in zip(b,a)) for b in x.tolist())]
            assert len(front)==len(ref) and torch.where(~dom.any(0))[0].tolist()==ref
            fronts.append(dict(channel_um=channel,optical=optical,tested=len(c),nondominated=len(front),max_sites=max(r['sites'] for r in front),front=front))
    assert len(candidates)==sum(f['tested'] for f in fronts)
    return dict(id='CQ-MULTI01',date='2026-12-02',torch=str(torch.__version__),combinations=len(candidates),nondominated=sum(f['nondominated'] for f in fronts),objectives=['maximize candidate sites','maximize edge clearance','maximize pair separation','minimize ideal gate error','minimize total thickness of the two gate dielectrics (geometric proxy only)'],fronts=fronts,thermal_constraint={'assumed_absorbed_power_uW':150,'assumed_max_rise_mK':50,'max_effective_local_R_K_per_W':.05/150e-6,'status':'unresolved for every candidate; no candidate-specific thermal input'},limitations='Cartesian combination of archived ideal models, not coupled multiphysics or neural training. Optical options stratified; assumed photon counts are not calibrated. No candidate-specific T2, transport, crosstalk, thermal performance, fabrication cost or yield. Nondominance is within each channel/optical family and depends on selected objectives; not a device release.')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',type=Path,default=Path(__file__).parent/'results');a=p.parse_args()
    files=[a.results/f'cq-{name}.json' for name in ('geo02','es03','optth01')]
    result=run(*(json.loads(f.read_text()) for f in files))
    result['input_sha256']={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    print(json.dumps(result,indent=2,allow_nan=False))
