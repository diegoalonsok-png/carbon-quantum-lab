function qec(){
 const seed=6120718;let s=seed;const random=()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return(s>>>0)/4294967296;};const parity=x=>{let p=0;while(x){x&=x-1;p^=1;}return p;};
 function code(d){
  const id=(x,y)=>y*d+x, X=[],Z=[];
  for(let y=0;y<d-1;y++)for(let x=0;x<d-1;x++)((x+y)%2===0?X:Z).push([id(x,y),id(x+1,y),id(x,y+1),id(x+1,y+1)]);
  for(let x=0;x<d-1;x++){if(x%2===1)X.push([id(x,0),id(x+1,0)]);else X.push([id(x,d-1),id(x+1,d-1)]);}
  for(let y=0;y<d-1;y++){if(y%2===0)Z.push([id(0,y),id(0,y+1)]);else Z.push([id(d-1,y),id(d-1,y+1)]);}
  const lx=Array.from({length:d},(_,y)=>id(0,y)),lz=Array.from({length:d},(_,x)=>id(x,0));
  const overlap=(a,b)=>a.filter(x=>b.includes(x)).length%2;
  if(X.length+Z.length!==d*d-1||X.some(a=>Z.some(b=>overlap(a,b)))||Z.some(a=>overlap(a,lx))||X.some(a=>overlap(a,lz))||!overlap(lx,lz))throw Error("invalid stabilizers");
  function decoder(checks,logical){
   const n=checks.length, adj=Array.from({length:n},()=>[]), boundary=Array.from({length:n},()=>[]), errors=[];
   for(let q=0;q<d*d;q++){const hits=checks.map((a,i)=>a.includes(q)?i:-1).filter(i=>i>=0),p=+logical.includes(q);if(hits.length<1||hits.length>2)throw Error("invalid incidence");errors.push([hits.reduce((m,i)=>m|(1<<i),0),p]);if(hits.length===1)boundary[hits[0]].push(p);else{const [a,b]=hits;adj[a].push([b,p]);adj[b].push([a,p]);}}
   const dist=[],lp=[],bd=[],bp=[];
   for(let i=0;i<n;i++){let ds=Array(n).fill(Infinity),ps=Array(n).fill(0),q=[i];ds[i]=0;let b=Infinity,bp0=0;for(let k=0;k<q.length;k++){let u=q[k];for(let p of boundary[u])if(ds[u]+1<b){b=ds[u]+1;bp0=ps[u]^p;}for(let [v,p] of adj[u])if(ds[v]===Infinity){ds[v]=ds[u]+1;ps[v]=ps[u]^p;q.push(v);}}dist.push(ds);lp.push(ps);bd.push(b);bp.push(bp0);}
   const memo=new Map([[0,[0,0]]]);function solve(mask){if(memo.has(mask))return memo.get(mask);let i=31-Math.clz32(mask&-mask),rest=mask^(1<<i),a=solve(rest),best=[a[0]+bd[i],a[1]^bp[i]];for(let m=rest;m;m&=m-1){let j=31-Math.clz32(m&-m),a=solve(rest^(1<<j)),w=a[0]+dist[i][j];if(w<best[0])best=[w,a[1]^lp[i][j]];}memo.set(mask,best);return best;}
   function fails(es){let m=0,p=0;for(let e of es){m^=errors[e][0];p^=errors[e][1];}return p!==solve(m)[1];}
   let exhaustive=0;function verify(start,remaining,es){if(!remaining){exhaustive++;if(fails(es))throw Error("correctable pattern failed");return;}for(let q=start;q<=d*d-remaining;q++)verify(q+1,remaining-1,[...es,q]);}
   for(let w=0;w<=(d-1)/2;w++)verify(0,w,[]);
   return {exhaustive,trial:p=>{let mask=0,l=0;for(const [m,q] of errors)if(random()<p){mask^=m;l^=q;}return l!==solve(mask)[1];}};
  }
  const xd=decoder(Z,lz),zd=decoder(X,lx);return{d,data:d*d,checks:X.length+Z.length,physical:2*d*d-1,exhaustive_X:xd.exhaustive,exhaustive_Z:zd.exhaustive,xd,zd};
 }
 const rows=[],tests=[],shots=20000;
 function wilson(k,n){const p=k/n,z=1.95996398454,den=1+z*z/n,mid=(p+z*z/(2*n))/den,rad=z*Math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den;return[Math.max(0,mid-rad),Math.min(1,mid+rad)];}
 for(let d of [3,5,7]){const c=code(d);tests.push({distance:d,data:c.data,checks:c.checks,total_standard_physical:c.physical,exhaustive_X:c.exhaustive_X,exhaustive_Z:c.exhaustive_Z});for(let p of [.005,.02,.05,.08]){let x=0,z=0,any=0;for(let i=0;i<shots;i++){let a=c.xd.trial(p),b=c.zd.trial(p);x+=a;z+=b;any+=a||b;}rows.push({distance:d,p_per_X_or_Z:p,shots,logical_X:x,logical_Z:z,logical_any:any,rate:any/shots,CI95:wilson(any,shots)});}}
 return{stage:"D9.7a",seed,shots_per_point:shots,scope:"Rotated planar CSS surface code, independent Bernoulli X and Z data faults (Y when both), perfect syndrome, minimum-weight pairing with boundary, one correction round; no gate, measurement, leakage, correlated noise or time dynamics. Not GENESIS hardware threshold or logical gate test.",tests,rows};
}
console.log(JSON.stringify(qec(),null,2));
