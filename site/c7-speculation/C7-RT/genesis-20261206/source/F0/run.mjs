// Illustrative independent-site fabrication yield; not an empirical GENESIS yield model.
const rows=[0.8,0.9,0.95,0.99,0.999].map(p=>({p,all64:p**64,all100:p**100}));
console.log(JSON.stringify({model:'independent identical complete-site acceptance probabilities; no spatial correlation or repair',rows,required_for_90_percent_all64:0.9**(1/64),required_for_90_percent_all100:0.9**(1/100)},null,2));
