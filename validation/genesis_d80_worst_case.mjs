// Independent audit of existing GENESIS D80; no new geometry search.
// Run: node validation/genesis_d80_worst_case.mjs site/c7-speculation/C7-RT/genesis-20261206/source/D80/results.json
import {readFileSync} from 'node:fs';
function audit(data) {
  const D=52.07,delta=.025,T=10000,pairs=[[0,1],[2,3],[0,2],[0,3],[1,2],[1,3]],sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),norm=v=>Math.hypot(...v);
  return data.results.map(g=>{
    const t=g.time_ns/1000, w=g.vector_nm, s=g.translation_nm, pos=[[0,0,0],w,s,add(w,s)];
    const err=[0,0,...g.cross_kHz.map(x=>x/1000)];
    const phases=Array.from({length:16},(_,k)=>Math.PI*t/2*pairs.reduce((a,[i,j],l)=>a+err[l]*(1-2*((k>>i)&1))*(1-2*((k>>j)&1)),0));
    const span=Math.max(...phases)-Math.min(...phases);
    if(span>=Math.PI)throw Error("phase span not in semicircle");
    const re=phases.reduce((a,x)=>a+Math.cos(x),0),im=phases.reduce((a,x)=>a+Math.sin(x),0),F=(16+re*re+im*im)/272;
    if(Math.abs(F-g.rows[0].mean)>1e-12)throw Error("nominal fidelity mismatch");
    const bondBounds=pairs.map(([i,j])=>{const r=norm(sub(pos[i],pos[j]));if(r<=delta)throw Error("invalid perturbation");return 2*D*(1/(r-delta)**3-1/r**3);});
    const radius=span/2+Math.PI*t/2*bondBounds.reduce((a,b)=>a+b,0);
    const worst=Math.sin(Math.min(Math.PI/2,radius)),pZ=-Math.expm1(-t/T)/2,noise=1-(1-pZ)**4;
    return {geometry:g.name,t_us:t,nominal_average_fidelity:F,nominal_half_diamond_distance:Math.sin(span/2),nominal_min_pure_state_fidelity:Math.cos(span/2)**2,max_bond_displacement_nm:delta,bond_coupling_error_bounds_MHz:bondBounds,deterministic_coherent_half_diamond_upper:worst,deterministic_coherent_average_fidelity_lower:(16*(1-worst**2)+1)/17,assumed_Tphi_us:T,pure_dephasing_half_diamond_distance:noise,combined_half_diamond_upper:Math.min(1,worst+noise)};
  });
}
console.log(JSON.stringify(audit(JSON.parse(readFileSync(process.argv[2], 'utf8'))), null, 2));
