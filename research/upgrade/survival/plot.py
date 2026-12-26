"""Render pointwise intervals from the locked-grid aggregate exports."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import pandas as pd,numpy as np
OUT=Path(__file__).resolve().parent/'results'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,
                     'pdf.fonttype':42,'axes.unicode_minus':True,'text.color':'#18394A','axes.labelcolor':'#18394A',
                    'xtick.color':'#244354','ytick.color':'#244354','axes.edgecolor':'#B1C2C9','axes.linewidth':.6})
data=pd.read_csv(OUT/'bands.csv')
fig,axs=plt.subplots(1,3,figsize=(7.0,3.45),sharex=True,sharey=True)
fig.subplots_adjust(left=.099,right=.98,bottom=.305,top=.828,wspace=.12)
for ax,(label,c,term,main,sub) in zip(axs,[('a','colon','stromal','Stromal grade','Colon cohort'),('b','MSI','stromal','Stromal grade','MSI strata'),('c','MSI','epithelial','Intraepithelial grade','MSI strata')]):
    x=data[(data.AI_included==1)&(data.cohort==c)&(data.term==term)]
    t=x.day.to_numpy()/365.25
    assert len(t)>150
    col,shade=('#006D70','#C9E7E5') if term=='stromal' else ('#87486C','#EAD6E1')
    ax.text(0,1.175,'('+label+')  '+main,transform=ax.transAxes,weight='bold',fontsize=8.6)
    ax.text(0,1.054,f'{sub}  ·  {int(x.n.iloc[0])} cases',transform=ax.transAxes,fontsize=8.2)
    ax.set_axisbelow(True);ax.grid(axis='y',color='#DBE4E8',lw=.5)
    ax.fill_between(t,x.lo.to_numpy(),x.hi.to_numpy(),color=shade,linewidth=0)
    ax.axhline(0,color='#536A76',lw=.8,ls=(0,(3,2)))
    ax.plot(t,x.beta.to_numpy(),color=col,lw=1.8,ls='-')
    ticks=[1,2,3,5]
    ax.set(xlim=(0,5.7),ylim=(-2.73,2.28),yticks=[-2,-1,0,1,2],xticks=ticks)
    ax.tick_params(length=2,pad=3,labelsize=8)
    for k in ticks:
        pt=x.loc[np.isclose(t,k)]
        ax.text(k,-.285,str(int(pt.at_risk.iloc[0])),ha='center',va='center',transform=ax.get_xaxis_transform(),fontsize=8.1)
    ax.text(.5,-.185,'Years from diagnosis',ha='center',va='center',transform=ax.transAxes,fontsize=8)
axs[0].set_ylabel(r'Log hazard ratio per grade, $\beta(t)$',fontsize=8.5)
axs[0].text(-.035,-.285,'At risk',transform=axs[0].transAxes,ha='right',va='center',fontsize=8.15,weight='bold')
fig.legend(handles=[Line2D([0],[0],color='#18394A',lw=1.8,label='Estimate'),Patch(facecolor='#D0DFE4',label='Pointwise 95% bootstrap interval'),
                    Line2D([0],[0],color='#536A76',lw=.8,ls=(0,(3,2)),label='Zero effect')],frameon=False,ncol=3,
           loc='lower center',bbox_to_anchor=(.5,.004),fontsize=8,handlelength=1.9,columnspacing=2)
fig.savefig(OUT/'effects.pdf',metadata={'CreationDate':None,'Title':'Continuous grade effects on overall survival'})
cache=OUT.parent/'cache';cache.mkdir(exist_ok=True)
fig.savefig(cache/'effects.png',dpi=160)
plt.close(fig)
