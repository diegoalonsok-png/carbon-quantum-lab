'use strict';
// CQ-NV01: magnetostatic field beneath an infinitely long, thin strip carrying uniform DC current.
// SI units. Does not predict sensitivity, coherence, noise, thermal load or quantum gate fidelity.
const MU0=4*Math.PI*1e-7;
function field(I,w,z){
 if(![I,w,z].every(Number.isFinite)||w<=0||z<=0)throw Error('invalid dimensions');
 return MU0*I/(Math.PI*w)*Math.atan(w/(2*z));
}
function numerical(I,w,z,N=20000){
 const dx=w/N;let sum=0;
 for(let j=0;j<N;j++){const x=-w/2+(j+.5)*dx;sum+=z/(x*x+z*z);}
 return MU0*I/(2*Math.PI*w)*sum*dx;
}
function run(){
 const rows=[];let maxRelativeError=0;
 for(const w_um of [.2,1,2])for(const I_uA of [1,10,100])for(const z_nm of [10,20,30,50,100]){
  const w=w_um*1e-6,I=I_uA*1e-6,z=z_nm*1e-9;
  const B=field(I,w,z),Bnum=numerical(I,w,z);
  const err=Math.abs(B-Bnum)/Math.abs(B);
  maxRelativeError=Math.max(maxRelativeError,err);
  if(err>1e-6||field(-I,w,z)!==-B||field(I,w,z*2)>=B)throw Error('validation failed');
  rows.push({width_um:w_um,current_uA:I_uA,distance_nm:z_nm,field_uT:B*1e6,maximum_Zeeman_shift_kHz:B*28.024e9/1e3});
 }
 const far=field(1e-6,1e-6,1e-3)/(MU0*1e-6/(2*Math.PI*1e-3));
 if(Math.abs(far-1)>1e-6)throw Error('far-field test failed');
 return {experiment:'CQ-NV01',cases:rows.length,maxRelativeError,farFieldRatio:far,rows,limitations:'Uniform infinitely long strip; maximum axial projection only, not actual measured ODMR contrast or sensitivity. Gate shielding, return currents, contact geometry and heating omitted.'};
}
if(typeof module!=='undefined')module.exports={field,numerical,run};
if(typeof require!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
