"""D9.1a supplemental detuning sensitivity, same independent-qutrit approximation."""
# Load definitions without repeating the nominal scan.
from pathlib import Path
exec(Path(__file__).with_name('run.py').read_text().split('out=[];n=64;')[0])
T=.3;shape='sine2';d=(np.arange(4)-target)*10;zero=np.zeros(4);amp=np.ones((4,2));n=256
rng=np.random.default_rng(6120692);z=rng.normal(size=(n,4));c=rng.normal(size=(n,4));g=rng.normal(size=(n,1,1));m=rng.normal(size=(n,1,2));p=phase(A(evolve(T,shape,d,zero,amp,256),T,d));rows=[]
for noise_kHz in [0,2,5,10,20,50]:
    for gain in [.001,.005]:
        aa=np.broadcast_to(1+gain*g+gain/2*m,(n,4,2));u=evolve(T,shape,d+noise_kHz/1000*z,noise_kHz/1000*c,aa,256);r=stats(A(u,T,d),p);rows.append(dict(detuning_sd_kHz=noise_kHz,gain_sd=gain,**r))
        print(noise_kHz,gain,r['mean_F'],r['p05_F'])
Path(__file__).with_name('sensitivity.json').write_text(json.dumps(dict(seed=6120692,samples=n,spacing_MHz=10,T_ns=300,shape=shape,scope='Tone-selective RWA, ideal fixed phase calibration; same common random draws; no dipolar interactions or bath',results=rows),indent=2)+'\n')
