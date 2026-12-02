// CQ-LOOP01: closed, finite, uniform-filament current loop; computational only.
// Run: node research/current_loop.mjs > research/results/cq-loop01.json
const mu=1e-7, gamma=28.024e9;
const sub=(a,b)=>a.map((x,i)=>x-b[i]), dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), norm=a=>Math.sqrt(dot(a,a));
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function seg(a,b,p){const A=sub(p,a),B=sub(p,b),u=norm(A),v=norm(B),c=cross(A,B),f=(1/u+1/v)/(u*v+dot(A,B));return c.map(x=>x*f);}
function field(w,L,z,d,I,n,returnPath=true){
  const p=[0,0,-z],sum=[0,0,0];
  for(let i=0;i<n;i++){const x=w*((i+.5)/n-.5), a=[x,-L/2,0],b=[x,L/2,0],c=[x+d,L/2,0],e=[x+d,-L/2,0];
    const edges=returnPath?[[a,b],[b,c],[c,e],[e,a]]:[[a,b]];
    for(const [s,t] of edges){const f=seg(s,t,p);for(let k=0;k<3;k++)sum[k]+=f[k];}
  }return sum.map(v=>v*mu*I/n);
}
const axes=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]].map(a=>a.map(v=>v/Math.sqrt(3)));
const rows=[];let maxGridDelta=0;
for(const width_um of [.2,1,5])for(const depth_nm of [10,30,50])for(const return_offset_um of [6,10,20])for(const current_nA of [14.1,100,1000]){
  const w=width_um*1e-6,L=10e-6,z=depth_nm*1e-9,d=return_offset_um*1e-6,I=current_nA*1e-9;
  const b=field(w,L,z,d,I,8192), coarse=field(w,L,z,d,I,4096),open=field(w,L,z,d,I,8192,false);
  maxGridDelta=Math.max(maxGridDelta,norm(sub(b,coarse))/norm(b));
  if(Math.abs(b[1])>norm(b)*1e-10)throw Error('symmetry');
  const shifts=axes.map(a=>dot(a,b)*gamma),openShift=Math.abs(dot(axes[0],open)*gamma);
  rows.push({width_um,depth_nm,return_offset_um,current_nA,field_nT:b.map(x=>x*1e9),open_field_nT:norm(open)*1e9,closed_field_nT:norm(b)*1e9,axis_shifts_Hz:shifts,open_axis_abs_Hz:openShift,min_abs_shift_Hz:Math.min(...shifts.map(Math.abs)),max_abs_shift_Hz:Math.max(...shifts.map(Math.abs))});
}
// Independent midpoint quadrature of one line segment vs closed form.
const a=[1e-6,-5e-6,0],b=[1e-6,5e-6,0],p=[0,0,-30e-9],v=sub(b,a),q=[0,0,0],N=20000;
for(let i=0;i<N;i++){const r=sub(p,a.map((x,k)=>x+v[k]*(i+.5)/N)),c=cross(v,r);for(let k=0;k<3;k++)q[k]+=c[k]/norm(r)**3/N;}
const check=norm(sub(q,seg(a,b,p)))/norm(q);
if(check>1e-6||maxGridDelta>1e-5)throw Error('convergence');
const out={id:'CQ-LOOP01',date:'2026-12-02',cases:rows.length,max_relative_grid_delta:maxGridDelta,independent_segment_relative_error:check,reference:rows.filter(r=>r.width_um===5&&r.depth_nm===30&&r.current_nA===14.1),rows,limitations:'Uniform equal-width coplanar rectangular loops, 10 um forward length, midpoint sensor under forward strip, ideal (100)-family diamond axes with coordinate axes aligned to cubic axes (surface normal z), no measured routing or conductivity, no noise or detection claim. Offsets are scenarios, not layout specifications.'};
console.log(JSON.stringify(out,null,2));