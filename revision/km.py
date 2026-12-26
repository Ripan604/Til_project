from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
import pandas as pd
root=Path(__file__).resolve().parents[1];p=root/'research/prognosis/results'
mpl.rcParams.update({'font.size':8,'pdf.fonttype':42})
data=pd.read_csv(p/'km.csv');risk=pd.read_csv(p/'risk.csv')
fig=plt.figure(figsize=(3.48,2.35))
ax=fig.add_axes([.152,.344,.805,.54])
ax.set(xticks=range(6),xlim=(-.09,5.08),yticks=[40,60,80,100],ylim=(35,102))
ax.grid(axis='y',lw=.4,c='#cbd4da');ax.spines[['right','top']].set_visible(False)
ax.tick_params(length=2,pad=2)
for j,(g,c,ls) in enumerate([('Below','#7e3453','-'),('At or above','#006e76','--')]):
    t=data[data.group==g];u=risk[risk.group==g]
    ax.step(t.days/365.25,100*t.survival,where='post',lw=1.3,ls=ls,color=c,label=g)
    ax.fill_between(t.days.values/365.25,100*t.lower95.values,100*t.upper95.values,step='post',color=c,alpha=.13)
    assert len(u)==6
    for x in u.itertuples():ax.text(x.years,-.42-.14*j,str(x.at_risk),va='center',ha='center',color=c,transform=ax.get_xaxis_transform())
    fig.text(.012,.112-.075*j,'Low' if not j else 'High',color=c,va='center')
fig.text(.019,.94,'Survival (%)',weight='bold')
fig.text(.05,.193,'At risk',fontsize=7)
fig.text(.55,.193,'Years since diagnosis',ha='center')
fig.legend(loc='upper right',frameon=False,ncol=2,handlelength=1.4,columnspacing=.8,borderaxespad=.1)
ax.text(.03,.09,'Log-rank P = %.3f'%risk.logrank_p.iloc[0],transform=ax.transAxes,fontsize=7.5)
fig.savefig(root/'manuscript/figures/colorectal-survival.pdf')
