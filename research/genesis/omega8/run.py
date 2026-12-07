import json, math
from pathlib import Path
from scipy.constants import physical_constants
M=12*physical_constants['atomic mass constant energy equivalent in MeV'][0]*1e6
m=physical_constants['electron mass energy equivalent in MeV'][0]*1e6
rows=[dict(keV=k,transfer_eV=2*k*1000*(k*1000+2*m)/M) for k in [30,100,145,150,175,200,250,300]]
thresholds=[dict(displacement_eV=d,threshold_keV=(math.sqrt(m*m+M*d/2)-m)/1000) for d in [30,35,40,45]]
out=dict(model='heavy stationary nucleus elastic collision approximation',rows=rows,thresholds=thresholds,all100=[dict(p=p,probability=p**100) for p in [.5,.9,.95,.99,.999]])
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
