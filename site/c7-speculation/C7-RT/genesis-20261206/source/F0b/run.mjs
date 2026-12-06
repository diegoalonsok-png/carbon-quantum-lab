function run(){
 const unit=.3567/4,basis=[[0,0,0],[-38,-38,-36],[-70,-64,-54],[-108,-102,-90]],A=[-128,-128,-128],B=[32,-32,0],moves=[];
 for(let z=0;z<3;z++)for(const a of [-2,2])for(const b of [-2,2]){let v=[0,0,0];v[(z+1)%3]=a;v[(z+2)%3]=b;moves.push(v);}
 let seed=61206081,s=seed;function rand(){s^=s<<13;s^=s>>>17;s^=s<<5;return(s>>>0)/4294967296;}
 function pair(a,b){let x=(a[0]-b[0])*unit,y=(a[1]-b[1])*unit,z=(a[2]-b[2])*unit,d2=x*x+y*y+z*z,d=Math.sqrt(d2);return[d,d===0?0:52.07*(1-(x+y+z)**2/d2)/(d2*d)];}
 const q05=a=>{let v=[...a].sort((x,y)=>x-y);return v[Math.floor(.05*(v.length-1))];},avg=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const scenarios=[[1,0],[1,.1],[1,.5],[1,1],[.99,.1],[.95,.1],[.95,.5]],shots=512,layouts=[];
 for(const n of [4,5]){
  let P=[],E=[];for(let y=0;y<n;y++)for(let x=0;x<n;x++){let i=P.length;for(const v of basis)P.push(v.map((a,k)=>a+x*A[k]+y*B[k]));for(let k=0;k<3;k++)E.push([i+k,i+k+1]);if(x<n-1)E.push([i+3,i+4]);if(y<n-1)E.push([i,i+4*n]);}
  let N=P.length,J0=E.map(([a,b])=>pair(P[a],P[b])[1]),rows=[];
  for(const [p,q] of scenarios){let occ=[],minDist=[],worst=[],edgeFractions=[],largest=[],fixedLargest=[],allFixedPass=0,allPresent=0,allGeometry=0,allIdealTime=0,adaptiveConnected=0,adaptive90=0,minSpacingPass=0,missingEdges=[];
   for(let t=0;t<shots;t++){
    let present=P.map(()=>rand()<p),pos=P.map(v=>{let move=rand()<q?moves[Math.floor(rand()*moves.length)]:[0,0,0];return v.map((x,k)=>x+move[k]);}),count=present.filter(Boolean).length,md=Infinity,adj=Array.from({length:N},()=>[]),fixed=Array.from({length:N},()=>[]);
    for(let a=0;a<N;a++)if(present[a])for(let b=a+1;b<N;b++)if(present[b]){let [d,j]=pair(pos[a],pos[b]);md=Math.min(md,d);if(d>=4&&Math.abs(j)>=.125){adj[a].push(b);adj[b].push(a);}}
    let Fmin=1,pass=0,available=0,ideal=0;
    E.forEach(([a,b],k)=>{if(!present[a]||!present[b])return;available++;let [d,j]=pair(pos[a],pos[b]),F=1-.8*Math.sin(Math.PI/4*(j/J0[k]-1))**2;Fmin=Math.min(Fmin,F);if(F>=.999)pass++;if(d>=4&&Math.abs(j)>=.125){ideal++;fixed[a].push(b);fixed[b].push(a);}});
    function component(graph){let seen=new Set(),max=0;for(let a=0;a<N;a++)if(present[a]&&!seen.has(a)){let queue=[a];seen.add(a);for(let i=0;i<queue.length;i++)for(let b of graph[queue[i]])if(!seen.has(b)){seen.add(b);queue.push(b);}max=Math.max(max,queue.length);}return max;}
    let L=component(adj),Lf=component(fixed);occ.push(count);minDist.push(md);worst.push(Fmin);edgeFractions.push(available?pass/available:0);largest.push(L);fixedLargest.push(Lf);missingEdges.push(E.length-available);
    if(count===N)allPresent++;if(md>=4)minSpacingPass++;if(count===N&&md>=4)allGeometry++;if(count===N&&md>=4&&pass===E.length)allFixedPass++;if(count===N&&md>=4&&ideal===E.length)allIdealTime++;if(count>0&&L===count)adaptiveConnected++;if(L>=Math.ceil(.9*N))adaptive90++;
   }
   rows.push({occupancy_p:p,one_FCC_translation_probability:q,shots,mean_occupied:avg(occ),all_present_rate:allPresent/shots,min_spacing_pass_rate:minSpacingPass/shots,all_present_and_spacing_rate:allGeometry/shots,all_fixed_timing_pass_rate:allFixedPass/shots,all_present_spacing_recalibrated_edges_pass_rate:allIdealTime/shots,mean_available_edge_fixed_timing_pass_fraction:avg(edgeFractions),worst_available_edge_F_p05:q05(worst),minimum_distance_nm_p05:q05(minDist),mean_missing_design_edges:avg(missingEdges),largest_fixed_component_mean:avg(fixedLargest),largest_fixed_component_p05:q05(fixedLargest),largest_adaptive_component_mean:avg(largest),largest_adaptive_component_p05:q05(largest),adaptive_connected_occupied_rate:adaptiveConnected/shots,adaptive_component_at_least_90pct_rate:adaptive90/shots});
  }
  layouts.push({N,nominal_edges:E.length,rows});
 }
 return{stage:"F0b",seed,shots_per_scenario:shots,FCC_translation_length_nm:Math.sqrt(8)*unit,scope:"Hypothetical independent missing sites and one nearest FCC translation of nitrogen anchors; same orientation and charge assumed for occupied sites. Not implantation or annealing simulation. Fixed timing is isolated longitudinal DQ entangler only; adaptive graph uses |J|>=0.125 MHz and pair distance>=4 nm; other couplings, noise, controls and fabrication ignored. Connected components are upper-bound connectivity screens, not qualified registers. 4 nm is a nominal design filter, not a physical cutoff.",layouts};
}
console.log(JSON.stringify(run(),null,2));
