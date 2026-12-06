function run(){
 const C=(r=0,i=0)=>[r,i], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]], cj=a=>[a[0],-a[1]], scale=(a,k)=>[a[0]*k,a[1]*k], exp=x=>[Math.cos(x),Math.sin(x)], abs2=a=>a[0]**2+a[1]**2;
 const mat=n=>Array.from({length:n},()=>Array.from({length:n},()=>C()));
 const A=3.03, om=1.6071992909410042, T=.31898556738266437, Js={outer:-.5421073698015015,central:-1.4948402493247035,horizontal:-1.044792190138991,vertical:.7922519105594159};
 // Determine actual signed coefficients from D9.4c lattice, not absolute values.
 const basis=[[0,0,0],[-38,-38,-36],[-70,-64,-54],[-108,-102,-90]], av=[-128,-128,-128],bv=[32,-32,0],u=.3567/4;
 const coupling=r=>{r=r.map(x=>x*u);let d=Math.hypot(...r);return 52.07*(1-(r.reduce((a,b)=>a+b,0)/d)**2)/d**3};
 Js.horizontal=coupling(av.map((x,i)=>x+basis[0][i]-basis[3][i]));Js.vertical=coupling(bv);
 function channel(J,wait,phi,steps){
  const states=[];
  for(let n=0;n<4;n++){
   let d=Array.from({length:4},(_,b)=>A*((1-(n>>1))* (b>>1)+(1-(n&1))*(b&1))+J*(b>>1)*(b&1));
   let a=[C(1),C(),C(),C()];
   function pulse(sign){let dt=T/steps, co=Math.cos(Math.PI*om*dt),si=C(0,-sign*Math.sin(Math.PI*om*dt)),p=d.map(x=>exp(-Math.PI*x*dt));
    for(let k=0;k<steps;k++){a=a.map((x,i)=>mul(x,p[i]));for(const bit of [2,1]){for(let i=0;i<4;i++)if(!(i&bit)){let j=i|bit,x=a[i],y=a[j];a[i]=add(scale(x,co),mul(si,y));a[j]=add(mul(si,x),scale(y,co));}}a=a.map((x,i)=>mul(x,p[i]));}}
   pulse(1);a=a.map((x,i)=>mul(x,exp(-2*Math.PI*d[i]*wait)));pulse(-1);states.push(a.map(x=>mul(x,exp(phi*((n>>1)+(n&1))))));
  }
  let G=mat(4),tar=[1,1,1,-1],tr=C(),s=0,f=0;
  for(let i=0;i<4;i++){s+=abs2(states[i][0]);tr=add(tr,scale(states[i][0],tar[i]));for(let j=0;j<4;j++){for(let k=0;k<4;k++)G[i][j]=add(G[i][j],mul(states[i][k],cj(states[j][k])));f+=tar[i]*tar[j]*G[i][j][0];}}
  return{G,returnF:(s+abs2(tr))/20,channelF:(4+f)/20,meanReturn:s/4,minReturn:Math.min(...states.map(a=>abs2(a[0])))};
 }
 const control={};for(const [k,J] of Object.entries(Js)){
  // Fixed original SQ amplitude and loading interval, optimize wait and one common phase only.
  let best=null;for(let i=0;i<=60;i++){const w=i*.025;const x=channel(J,w,0,32);
   for(let j=0;j<64;j++){let phi=2*Math.PI*j/64;let f=0;for(let a=0;a<4;a++)for(let b=0;b<4;b++){let sign=(a===3?-1:1)*(b===3?-1:1),p=phi*((a>>1)+(a&1)-(b>>1)-(b&1));f+=sign*mul(x.G[a][b],exp(p))[0];}f=(4+f)/20;if(!best||f>best.f)best={w,phi,f};}}
  const v=channel(J,best.w,best.phi,256),v2=channel(J,best.w,best.phi,512);
  control[k]={J_MHz:J,wait_us:best.w,phase_rad:best.phi,load_us:T,Rabi_MHz:om,total_us:2*T+best.w,...v2,convergence_max_G:Math.max(...v.G.flatMap((row,i)=>row.map((x,j)=>Math.sqrt(abs2(add(x,scale(v2.G[i][j],-1)))))))};
 }
 const idealG=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>C((i===3?-1:1)*(j===3?-1:1))));
 function H(r,bit){let n=r.length,v=mat(n),s=1/Math.sqrt(2);for(let i=0;i<n;i++)for(let j=0;j<n;j++)v[i][j]=scale(add(add(scale(r[i&~bit][j&~bit],1),scale(r[i&~bit][j|bit],j&bit?-1:1)),add(scale(r[i|bit][j&~bit],i&bit?-1:1),scale(r[i|bit][j|bit],(i&bit?-1:1)*(j&bit?-1:1)))),s*s);return v;}
 function CZ(r,G,a,b){return r.map((row,i)=>row.map((z,j)=>mul(z,G[(i&a?2:0)+(i&b?1:0)][(j&a?2:0)+(j&b?1:0)])));}
 function CX(r,G,a,b){return H(CZ(H(r,b),G,a,b),b);}
 function move(r,G){let x=mat(8);for(let i=0;i<4;i++)for(let j=0;j<4;j++)x[2*i][2*j]=r[i][j];x=CX(CX(CX(x,G,2,1),G,1,2),G,2,1);let y=mat(4);for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<2;k++){let a=(i>>1)*4+k*2+(i&1),b=(j>>1)*4+k*2+(j&1);y[i][j]=add(y[i][j],x[a][b]);}return y;}
 let bell=mat(4);for(let i of [0,3])for(let j of [0,3])bell[i][j]=C(.5);
 const F=r=>(r[0][0][0]+r[3][3][0]+r[0][3][0]+r[3][0][0])/2;
 const trace=r=>r.reduce((s,row,i)=>s+row[i][0],0);
 function grid(n){let N=4*n*n,adj=Array.from({length:N},()=>[]),edges=0;function edge(a,b,k){adj[a].push([b,k]);adj[b].push([a,k]);edges++;}
  for(let y=0;y<n;y++)for(let x=0;x<n;x++){let i=4*(y*n+x);edge(i,i+1,"outer");edge(i+1,i+2,"central");edge(i+2,i+3,"outer");if(x<n-1)edge(i+3,i+4,"horizontal");if(y<n-1)edge(i,i+4*n,"vertical");}
  let q=[0],route=Array(N).fill(null),rs=Array(N),ideal=Array(N),times=Array(N).fill(0),hops=Array(N).fill(0),path=Array(N);route[0]=-1;rs[0]=bell;ideal[0]=bell;path[0]=[0];
  for(let i=0;i<q.length;i++){let a=q[i];for(let [b,k] of adj[a])if(route[b]===null){route[b]=a;q.push(b);rs[b]=move(rs[a],control[k].G);ideal[b]=move(ideal[a],idealG);times[b]=times[a]+3*control[k].total_us;hops[b]=hops[a]+1;path[b]=[...path[a],b];}}
  // Illustrative memory dephasing on destination only, then independent Z-basis readout flip.
  function read(r){let dephase=Math.exp(-100/10000),z=r.map((row,i)=>row.map((a,j)=>scale(a,((i^j)&1)?dephase:1)));let zz=z[0][0][0]+z[3][3][0]-z[1][1][0]-z[2][2][0];let xx=2*(z[0][3][0]+z[1][2][0]);return {after_storage_bell_F:F(z),Z_correlation_readout_success:(1+.98*zz)/2,X_correlation_readout_success:(1+.98*xx)/2};}
  let all=q.map(i=>({site:i,hops:hops[i],path:path[i],time_us:times[i],bell_F:F(rs[i]),ideal_bell_F:F(ideal[i]),trace:trace(rs[i]),...read(rs[i])}));return{N,edges,reachable:q.length,max_hops:Math.max(...hops),min_ideal_F:Math.min(...all.map(x=>x.ideal_bell_F)),min_channel_F:Math.min(...all.map(x=>x.bell_F)),max_trace_error:Math.max(...all.map(x=>Math.abs(x.trace-1))),destination:all.find(x=>x.site===N-1),routes:all};}
 return {stage:"D9.6a",scope:"End-to-end routing screen; nuclear Schur channels from two-electron SQ longitudinal model, fresh reset and parking assumed each gate, ideal nuclear H, initialization and reference, no simultaneous gates or spectator hyperfine/transverse/dynamic error; hypothetical 100 us memory T2=10 ms and 1% destination readout flip; not full many-body validation.",control,layouts:[grid(4),grid(5)]};
}
console.log(JSON.stringify(run(),null,2));
