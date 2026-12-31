"""Render the fixed results figure with matplotlib (optional dependency)."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
root=Path(__file__).resolve().parents[1]
with (root/'results/summary.csv').open() as f:
    rows=list(csv.DictReader(f))
navy='#163246'; slate='#455e70'; teal='#00786e'; violet='#5055ac'
fig,axes=plt.subplots(1,2,figsize=(12,5.9))
fig.subplots_adjust(left=.084,right=.968,top=.694,bottom=.197,wspace=.17)
fig.text(.051,.928,'CCSS-TOOLBOX     /     SYNTHETIC STUDY 01',color=teal,size=10,weight='bold')
fig.text(.966,.928,'Hadj Abdelkader Benzater',ha='right',color=slate,size=10)
fig.text(.05,.842,'How receiver phase changes the effect of VDS',size=23,weight='bold',color=navy)
for ax,case,title in zip(axes,['aligned','balanced'],['All receivers aligned','Two receivers reversed']):
    ax.set_title(title,loc='left',color=navy,fontsize=14,pad=14,fontweight='semibold')
    vals=[r for r in rows if r['case']==case and r['solver']=='MRMP']
    x=np.array([int(r['snr_db']) for r in vals])
    ax.set_xlim(-16,11); ax.set_ylim(-.02,1.045);ax.set_yticks(np.linspace(0,1,6))
    ax.set_xticks(x)
    ax.axvline(-5,ls=':',lw=1.35,color='#9ab0c1')
    for key,style,color,label in [('raw','--o',violet,'MRMP'),('vds','-s',teal,'MRMP with VDS')]:
        y=np.array([float(r['f1_'+key]) for r in vals])
        ax.plot(x,y,style,lw=2.4,ms=6,color=color,mfc='white' if key=='raw' else color,mew=1.6,label=label)
        lower = (case=='aligned')==(key=='raw')
        ax.annotate(f'{y[2]:.3f}',(x[2],y[2]),xytext=(8,-15) if lower else (-8,9),textcoords='offset points',ha='left' if lower else 'right',fontsize=10.5,fontweight='bold',color=color,bbox={'facecolor':'white','edgecolor':'none','alpha':.88,'pad':1.4})
    ax.tick_params(axis='both',colors=slate,labelsize=10,length=0,pad=7)
    ax.set_xlabel('Measurement SNR (dB)',color=slate,labelpad=7)
    ax.set_axisbelow(True);ax.grid(axis='y',linewidth=.7,color='#d9e2e8')
    for edge in ax.spines.values():edge.set_visible(False)
axes[0].set_ylabel('Mean bin F1',color=navy,labelpad=9)
axes[0].legend(loc='lower right',frameon=False,fontsize=10,labelcolor=navy)
fig.text(.052,.047,'100 paired trials per SNR. Each run reports 6 of 128 bins using 64 measurements per receiver. Labels show means at −5 dB.',fontsize=10,color=slate)
fig.savefig(root/'docs/phase-study.png',dpi=155)
