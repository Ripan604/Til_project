"""Regenerate the aggregate site sensitivity figure for two-column width."""
from inputs import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
matplotlib.rcParams.update({'font.family':'DejaVu Sans','font.size':8.2,'pdf.fonttype':42})
z=pd.read_csv(out/'sites.csv',dtype={'site':'str'})
z=z[z.included].sort_values(['n','site'],ascending=[False,True]).reset_index(drop=True)
summ=json.loads((out/'heterogeneity.json').read_text())
navy='#142e47';teal='#066864';grey='#466375';orange='#934916'
fig=plt.figure(figsize=(7.06,3.54),facecolor='white')
ax=fig.add_axes([.025,.16,.95,.82])
ax.set_xlim(-1.67,2.33);ax.set_ylim(-1.18,13.73);ax.invert_yaxis()
ax.set_axis_off()
def label(x,y,title,align='left',weight='normal',color=navy,size=8.1):
    ax.text(x,y,title,ha=align,va='center',fontweight=weight,color=color,fontsize=size)
for val in [-1.,-.5,0.,.5,1.]:
    ax.plot([val,val],[-.54,12.68],lw=.7 if val else 1.05,color='#c5d4d8' if val else grey,ls='-' if val else '--',zorder=-1)
    label(val,13.27,('%g'%val).replace('-','−'),'center',color=grey)
for pos,title,align in [(-1.66,'Site','left'),(-1.24,'n','right'),(0.,'Stromal minus intraepithelial correlation','center'),(2.22,'Difference (95% CI)','right')]:
    label(pos,-.86,title,align,'bold')
for k in [-.53,10.53]:
    ax.axhline(k,color=grey,lw=.7)
def fmt(q):return ('%.3f'%q).replace('-','−')
def ci(est,l,h):return f'{fmt(est)} ({fmt(l)}, {fmt(h)})'
for i,row in z.iterrows():
    c=orange if row.unstable else teal
    label(-1.66,i,row.site+('*' if row.unstable else ''),'left',color=c,weight='bold')
    label(-1.24,i,str(row.n),'right')
    ax.plot([row.lower,row.upper],[i,i],lw=1.15,color=c,solid_capstyle='round')
    ax.plot(row.D,i,'o',ms=4.2,color=c)
    label(2.22,i,ci(row.D,row.lower,row.upper),'right',color=c if row.unstable else navy)
r=summ['HK'];est=summ['estimate']
label(-1.66,11.25,'RE mean','left','bold')
ax.fill([r['lower'],est,r['upper'],est],[11.25,11.,11.25,11.50],color=navy)
label(2.22,11.25,ci(est,r['lower'],r['upper']),'right','bold')
label(-1.66,12.22,'95% PI','left','bold')
ax.plot([r['pred_low'],r['pred_high']],[12.22,12.22],lw=1.9,color=grey,marker='|',ms=6)
label(2.22,12.22,f"({fmt(r['pred_low'])}, {fmt(r['pred_high'])})",'right','bold')
fig.text(.025,.099,'11 of 16 sites met the ≥10-case and variability criteria (374 of 392 patients).',color=navy,fontsize=8.1)
fig.text(.025,.052,'RE mean uses REML with Hartung–Knapp limits. PI denotes the approximate prediction interval.',color=grey,fontsize=8.0)
fig.text(.025,.009,'* Site DM had 402 undefined bootstrap estimates. Its interval uses the 9,598 estimable replicates.',color=orange,fontsize=8.0)
fig.savefig(out/'site_sensitivity.pdf',metadata={'CreationDate':None})
cache=base/'cache';cache.mkdir(exist_ok=True)
fig.savefig(cache/'site_sensitivity.png',dpi=145)

