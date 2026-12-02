"""CQ-OPTTH01: illustrative optical and thermal budgets; no measured device parameters."""
import json, math, torch

def run():
    torch.set_num_threads(1)
    d=torch.float64
    # Hypothetical collection cases from supplement; emitted photons are swept, not validated.
    collections=torch.tensor([.28,.55,.62],dtype=d)
    emitted=torch.tensor([1.,3.,10.,30.],dtype=d)
    background=torch.tensor([0.,.1,1.],dtype=d)
    contrast=torch.tensor([.05,.10,.15],dtype=d)
    grid=torch.cartesian_prod(collections,emitted,background,contrast)
    eta=grid[:,0]*.78*.65
    bright=grid[:,1]*eta; dark=bright*(1-grid[:,3]); b=grid[:,2]
    # N independent pairs of Poisson bright/dark readings; no technical noise.
    n=torch.ceil(100*(bright+dark+2*b)/(bright-dark)**2).to(torch.int64)
    assert torch.all(n>0)
    assert torch.all((n*(bright-dark)**2/(bright+dark+2*b))>=100-1e-10)
    rows=[]
    for c in collections:
        mask=(grid[:,0]==c)&(grid[:,1]==30)&(grid[:,2]==0)&(grid[:,3]==.10)
        i=int(torch.where(mask)[0][0]); rows.append(dict(collection=float(c),efficiency=float(eta[i]),detected_bright=float(bright[i]),pairs_snr10=int(n[i])))
    # Effective linear thermal resistance at the hypothetical operating point only.
    # Absorbed optical/RF power, parasitic load and Rth are not measured.
    thermal=torch.cartesian_prod(torch.tensor([.01,.1,1.],dtype=d),torch.tensor([1.,10.,50.],dtype=d),torch.tensor([10.,30.,50.],dtype=d),torch.tensor([100.,1000.,10000.],dtype=d))
    p_channel=14.1e-9*.010
    power=100e-6*thermal[:,0]+1e-6*(thermal[:,1]+thermal[:,2])+p_channel
    rise=power*thermal[:,3]
    feasible=rise<=.05
    return dict(id='CQ-OPTTH01',torch=str(torch.__version__),optical_cases=len(grid),optical_reference=rows,optical_pairs_range=[int(n.min()),int(n.max())],thermal_cases=len(thermal),thermal_cases_delta_t_le_50mK=int(feasible.sum()),thermal_delta_K_range=[float(rise.min()),float(rise.max())],channel_power_W=p_channel,reference_thermal_max_R_K_per_W_at_150uW=.05/150e-6,limitations='Hypothetical parameter sweep; Poisson-only paired counts, no measured emission, contrast, background, absorption, cooling capacity or thermal resistance. Scenario counts are not probabilities. Linear thermal approximation not valid over arbitrary temperature ranges.')
if __name__=='__main__':print(json.dumps(run(),indent=2))
