import fs from 'node:fs';
function audit(input){
 const a=.3567,u=a/4,neighbors=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],axis=neighbors[0],key=v=>v.join(","),add=(v,w)=>v.map((x,i)=>x+w[i]),sub=(v,w)=>v.map((x,i)=>x-w[i]),dist=(v,w)=>Math.hypot(...sub(v,w))*u;
 const isA=v=>v.every(x=>Number.isInteger(x)&&x%2===0)&&v.reduce((s,x)=>s+x,0)%4===0,isB=v=>isA(sub(v,axis));
 const layouts=input.candidates[0].layouts.map(l=>{
  const N=l.positions_quarter_cells,V=N.map(n=>add(n,axis)),nset=new Set(N.map(key)),vset=new Set(V.map(key));
  let minNV=Infinity,minVV=Infinity,minNN=Infinity,unintended=0,valid=0;
  for(let i=0;i<N.length;i++){
   if(isA(N[i])&&isB(V[i])&&neighbors.some(w=>key(add(N[i],w))===key(V[i])))valid++;
   for(let j=0;j<N.length;j++)if(i!==j){minNV=Math.min(minNV,dist(N[i],V[j]));if(neighbors.some(w=>key(add(N[i],w))===key(V[j])))unintended++;}
   for(let j=i+1;j<N.length;j++){minVV=Math.min(minVV,dist(V[i],V[j]));minNN=Math.min(minNN,dist(N[i],N[j]));}
  }
  if(valid!==N.length||nset.size!==N.length||vset.size!==N.length||V.some(v=>nset.has(key(v)))||unintended)throw Error("invalid defect map");
  return{N:N.length,nitrogen_sites:N.length,vacancy_sites:V.length,modified_lattice_sites:N.length+V.length,valid_N_V_pairs:valid,unintended_nearest_neighbor_N_V_pairs:unintended,min_N_N_nm:minNN,min_V_V_nm:minVV,min_other_N_V_nm:minNV,selected_edges:l.selected_edges,defects:N.map((n,i)=>({id:i,nitrogen_quarter_cells:n,vacancy_quarter_cells:V[i]}))};
 });
 return {stage:"F0d",scope:"Exact target-site bookkeeping in an ideal unrelaxed diamond lattice, nitrogen anchors on FCC A and vacancies on FCC B. Not DFT, vacancy kinetics, process yield or physical qubit validation. N-to-V [111] convention; crystallographic axis rather than spin polarity.",lattice_a_nm:a,N_to_V_offset_quarter_cells:axis,N_to_V_bond_nm:Math.sqrt(3)*u,layouts};
}
const input=JSON.parse(fs.readFileSync(new URL('../F0c/results.json',import.meta.url),'utf8'));
console.log(JSON.stringify(audit(input),null,2));
