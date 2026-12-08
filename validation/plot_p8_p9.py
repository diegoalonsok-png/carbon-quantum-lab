"""Plot recorded P8 resets, P9 pulse sweep and P11 repeated memory round trips.
Usage: python plot_p8_p9.py [directory containing P8/P9 JSON/CSV] [output directory]
"""
import csv,json,sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).parent
out.mkdir(parents=True,exist_ok=True)
p8=json.loads((base/'hbn_p8_results.json').read_text())
resets=sorted((int(k),v['recovered']*100) for k,v in p8['resets'].items())
fig,ax=plt.subplots(figsize=(8,4.5));ax.semilogx(*zip(*resets),marker='o');ax.set(xlabel='Resets during one storage interval',ylabel='Recovered Bell overlap (%)',title='P8 — reset stress, not repeated memory round trips',ylim=(0,100));ax.grid(alpha=.25);fig.tight_layout();fig.savefig(out/'p8_reset.png',dpi=170);plt.close(fig)
rows=list(csv.DictReader((base/'hbn_p9_sweep.csv').open()));r=sorted({float(v['R_MHz']) for v in rows});e=sorted({float(v['echoR_MHz']) for v in rows});a=np.full((len(e),len(r)),np.nan)
for v in rows:a[e.index(float(v['echoR_MHz'])),r.index(float(v['R_MHz']))]=100*float(v['F_phase'])
fig,ax=plt.subplots(figsize=(8,4.5));im=ax.imshow(a,aspect='auto',origin='lower');ax.set_xticks(range(len(r)),[f'{x:g}' for x in r]);ax.set_yticks(range(len(e)),[f'{x:g}' for x in e]);ax.set(xlabel='Mean Rabi rate (MHz)',ylabel='Echo Rabi rate (MHz)',title='P9 — Bell overlap after phase calibration (%)');fig.colorbar(im,ax=ax);fig.tight_layout();fig.savefig(out/'p9_heatmap.png',dpi=170);plt.close(fig)
p11=out/'hbn_p11_results.json'
if p11.exists():
    rows=json.loads(p11.read_text())['rows'];fig,ax=plt.subplots(figsize=(8,4.5))
    for k in ('reference','optimistic','optimistic_no_extra_reset_phase'):
        rr=[v for v in rows if v['scenario']==k];ax.semilogx([v['cycles'] for v in rr],[100*v['bell_overlap'] for v in rr],marker='o',label=k.replace('_',' '))
    ax.axhline(50,ls='--',label='Bell witness threshold');ax.set(xlabel='Consecutive memory round trips',ylabel='Bell overlap (%)',title='P11 — no state re-preparation',ylim=(0,102));ax.legend(fontsize=8);ax.grid(alpha=.25);fig.tight_layout();fig.savefig(out/'p11_repeat.png',dpi=170);plt.close(fig)
