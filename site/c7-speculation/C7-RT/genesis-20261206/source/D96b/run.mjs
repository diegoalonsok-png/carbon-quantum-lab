import fs from 'node:fs';
function benchmark(input){
 const c=(r=0,i=0)=>[r,i],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],scale=(a,s)=>[a[0]*s,a[1]*s],mat=n=>Array.from({length:n},()=>Array.from({length:n},()=>c()));
 const ideal=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>c((i===3?-1:1)*(j===3?-1:1))));
 const bell=mat(4);for(const i of [0,3])for(const j of [0,3])bell[i][j]=c(.5);
 function H(r,b){let v=mat(r.length);for(let i=0;i<r.length;i++)for(let j=0;j<r.length;j++)v[i][j]=scale(add(add(r[i&~b][j&~b],scale(r[i&~b][j|b],j&b?-1:1)),add(scale(r[i|b][j&~b],i&b?-1:1),scale(r[i|b][j|b],(i&b?-1:1)*(j&b?-1:1)))),.5);return v;}
 function CX(r,G,a,b){r=H(r,b);r=r.map((row,i)=>row.map((z,j)=>mul(z,G[(i&a?2:0)+(i&b?1:0)][(j&a?2:0)+(j&b?1:0)])));return H(r,b);}
 function move(r,G,count){let x=mat(8);for(let i=0;i<4;i++)for(let j=0;j<4;j++)x[2*i][2*j]=r[i][j];x=CX(CX(x,G,2,1),G,1,2);if(count===3)x=CX(x,G,2,1);let y=mat(4);for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<2;k++)y[i][j]=add(y[i][j],x[(i>>1)*4+k*2+(i&1)][(j>>1)*4+k*2+(j&1)]);return y;}
 const fidelity=r=>(r[0][0][0]+r[3][3][0]+r[0][3][0]+r[3][0][0])/2;
 const trace=r=>r.reduce((s,row,i)=>s+row[i][0],0);
 function edge(a,b,n){const d=Math.abs(a-b);return d===4*n?"vertical":Math.floor(a/4)!==Math.floor(b/4)?"horizontal":Math.min(a,b)%4===1?"central":"outer";}
 function route(path,n,count,isIdeal){let r=bell,t=0;for(let k=1;k<path.length;k++){const e=edge(path[k-1],path[k],n);r=move(r,isIdeal?ideal:input.control[e].G,count);t+=count*input.control[e].total_us;}return{F:fidelity(r),trace:trace(r),time_us:t};}
 const layouts=input.layouts.map(l=>{let n=Math.sqrt(l.N/4);let results=l.routes.map(v=>({site:v.site,hops:v.hops,two:route(v.path,n,2,false),three:route(v.path,n,3,false),ideal:route(v.path,n,2,true)}));return{N:l.N,max_hops:l.max_hops,all_routes:results,destination:results.find(v=>v.site===l.N-1),min_two_F:Math.min(...results.map(v=>v.two.F)),max_ideal_error:Math.max(...results.map(v=>Math.abs(v.ideal.F-1))),max_trace_error:Math.max(...results.flatMap(v=>[Math.abs(v.two.trace-1),Math.abs(v.three.trace-1)])),max_previous_reproduction_error:Math.max(...results.map((v,i)=>Math.abs(v.three.F-l.routes[i].bell_F)))};});
 // Classical admission mock: only prequalified test commands; never certify a physical result.
 const state=new Set();const digest="D96a-reference-v1";
 function admit(cmd){if(!cmd||typeof cmd.id!=="string"||!cmd.id||cmd.op!=="MOVE_TEST"||cmd.model!==digest||!Number.isInteger(cmd.destination)||cmd.source!==0||cmd.destination<0||!Number.isInteger(cmd.N)||!layouts.some(l=>l.N===cmd.N)||cmd.destination>=cmd.N||typeof cmd.blank!=="boolean"||typeof cmd.mode!=="string"||!["ideal_test","candidate"].includes(cmd.mode))return "INVALID_COMMAND";if(state.has(cmd.id))return "DUPLICATE";state.add(cmd.id);if(!cmd.blank)return "DESTINATION_NOT_BLANK";if(cmd.mode==="candidate")return "PHYSICAL_QUALIFICATION_REQUIRED";return "SIMULATION_ONLY";}
 const valid={id:"A",op:"MOVE_TEST",model:digest,source:0,destination:99,N:100,blank:true,mode:"ideal_test"};
 const cases=[["valid ideal",valid,"SIMULATION_ONLY"],["duplicate",valid,"DUPLICATE"],["invalid opcode",{...valid,id:"B",op:"UNKNOWN"},"INVALID_COMMAND"],["out of range",{...valid,id:"C",destination:100},"INVALID_COMMAND"],["stale model",{...valid,id:"D",model:"obsolete"},"INVALID_COMMAND"],["occupied target",{...valid,id:"E",blank:false},"DESTINATION_NOT_BLANK"],["unqualified physical",{...valid,id:"F",mode:"candidate"},"PHYSICAL_QUALIFICATION_REQUIRED"],["nonintegral site",{...valid,id:"G",destination:1.5},"INVALID_COMMAND"],["missing input",null,"INVALID_COMMAND"]];
 const admission=cases.map(([test,command,expected])=>({test,expected,actual:admit(command)}));for(const x of admission)x.pass=x.expected===x.actual;
 const budget=[18,23].flatMap(h=>[2,3].map(g=>{let n=h*g,p=((4*.999-1)/3)**(1/n);return{hops:h,gates_per_hop:g,gates:n,illustrative_independent_depolarizing_Favg_for_0p999:(1+3*p)/4};}));
 return{stage:"D9.6b",scope:"Reduced nominal Schur-channel MOVE with blank destination, ideal nuclear H and reset, origin site zero; no joint physical dynamics. Admission is a synchronous in-memory software mock, not deployed interface. Model label is not a cryptographic integrity check. No physical operation authorised.",layouts,admission,budget};
}
const input=JSON.parse(fs.readFileSync(new URL('../D96a/results.json',import.meta.url),'utf8'));
console.log(JSON.stringify(benchmark(input),null,2));
