"""Regenerate vector figures and numerical LaTeX from the aggregate records."""
from pathlib import Path
import pandas as pd, numpy as np,json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
O=Path(__file__).resolve().parent;R=O.parent;F=R/'manuscript/figures';F.mkdir(exist_ok=True)
B=R/'research'
ink='#183449';teal='#006D72';ochre='#974510';blue='#214e97'
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':8.6,'text.color':ink,'xtick.color':ink,'axes.labelcolor':ink})
def put(dest,s): (R/'manuscript'/dest).write_text(s,encoding='utf8')
def q(x,n=3):return f'{x:.{n}f}'.replace('-','−')
def interval(a):return f'{q(a.value)} ({q(a.lo)} to {q(a.hi)})'
def ci(a):return ('$'+interval(a).replace('−','-').replace(' (','$ ($').replace(' to ','$ to $').replace(')','$)'))
p=pd.read_csv(O/'components.csv').set_index(['series','metric'])
def triple(i,k):return tuple(p.loc[(i,k),['value','lo','hi']].values)
names=['Saltz','Zhang whole','Zhang tumour','Zhang density']
f,aa=plt.subplots(1,3,figsize=(7.13,2.58),gridspec_kw={'width_ratios':[1.6,1.1,1.12]})
f.subplots_adjust(left=.176,right=.983,top=.725,bottom=.185,wspace=.22)
for ax,t,limits,ticks in zip(aa,['A    Rank correlations','B    Grade gap','C    Gap change'],[(.13,.62),(-.07,.245),(-.215,.091)],[[.2,.3,.4,.5,.6],[0,.1,.2],[-.2,-.1,0]]):
    ax.set(title='',xlim=limits,xticks=ticks,ylim=(3.47,-.5),yticks=[])
    ax.set_title(t,fontsize=9,fontweight='bold',color=ink,loc='left',pad=6)
    ax.spines[:].set_visible(False)
    ax.grid(axis='x',color='#dfe7eb',lw=.7);ax.tick_params(length=0)
    if limits[0]<0:ax.axvline(0,ls='--',lw=.85,c='#647782')
    for j in range(4):
        if j%2==0:ax.axhspan(j-.48,j+.48,color='#edf4f6',zorder=-2)
for j,i in enumerate(names):
    aa[0].text(-.043,j,i,transform=aa[0].get_yaxis_transform(),va='center',ha='right',weight='bold' if j==0 else 'normal')
    for col,k,dy,c,ma,lab in [(0,'rhoS',-.16,teal,'s','Stromal'),(0,'rhoE',.16,ochre,'o','Intraepithelial'),(1,'gap',0,ink,'D','Stromal minus intraepithelial'),(2,'dGap',0,blue,'^','Change from Saltz')]:
        if j==0 and col==2:aa[col].text(.23,j,'Reference',va='center',transform=aa[col].get_yaxis_transform());continue
        v,l,h=triple(i,k)
        aa[col].plot([l,h],[j+dy]*2,c=c,lw=1.5)
        aa[col].plot(v,j+dy,ma,c=c,ms=5,mec='white',mew=.45,label=lab if j==(1 if col==2 else 0) else None)
f.legend(loc='upper center',frameon=False,ncol=4,columnspacing=1.2,handletextpad=.25,handlelength=1)
f.savefig(F/'components.pdf')
g=pd.read_csv(B/'pathology/results/grade_changes.csv').set_index(['sample','scheme'])
site=json.loads((B/'upgrade/structure/results/heterogeneity.json').read_bytes())
msi=pd.read_csv(B/'extension/clinical/contrasts.csv')
rec=[('Released codes',392,*triple('Primary','gap')),('Middle grades merged',392,*g.loc[('paired','merge_12'),['gap','lo','hi']])]
rec.extend([(m,324,*triple(m,'gap')) for m in names])
rec.extend([(k,int(a.n),a.estimate,a.lower,a.upper) for k,(_,a) in zip(['MSI-high','Microsatellite stable'],msi.iloc[:2].iterrows())])
rec.append(('Site-weighted mean',site['n_covered'],site['estimate'],site['HK']['lower'],site['HK']['upper']))
b=pd.DataFrame(rec,columns=['series','n','value','lo','hi']);b.to_csv(O/'forest.csv',index=False)
f=plt.figure(figsize=(7.1,3.13));ax=f.add_axes([.348,.163,.357,.744])
ax.set(yticks=[],xticks=np.arange(-3,4)*.1,xlim=(-.32,.32),ylim=(9.55,-.67),xlabel='Stromal minus intraepithelial correlation')
ax.axvline(0,c='#526f7b',lw=.9,ls='--');ax.spines[['top','left','right']].set_visible(False)
for x,t in [(.012,'Measure or population'),(.324,'n'),(.727,'Estimate (95% interval)')]:f.text(x,.942,t,weight='bold',ha='right' if t=='n' else 'left')
for j,(_,r) in enumerate(b.iterrows()):
    y=j+.42*(int(j>=2)+int(j>=6)+int(j>=8));c=teal if j<2 else ink if j<6 else ochre if j<8 else blue
    if j in [2,6,8]:ax.plot([-.95,1.803],[y-.685]*2,color='#bed0d6',lw=.6,transform=ax.get_yaxis_transform(),clip_on=False)
    ax.plot([r.lo,r.hi],[y,y],lw=1.6,c=c)
    ax.plot(r.value,y,['D','o','s','s','s','s','^','^','D'][j],ms=5.7,mec='white',mew=.6,c=c)
    for x,t in [(.012,r.series),(.324,str(r.n)),(.727,interval(r))]:
        f.text(x,.163+.744*(9.55-y)/10.22,t,va='center',ha='right' if x==.324 else 'left',color=c,fontsize=8.25,weight='bold' if j==0 else 'normal')
f.savefig(F/'summary.pdf')
rows=[]
for k in ['rhoS','rhoE','gap','dS','dE','dGap']:
    rows.append(dict(rhoS=r'$\rho_S$',rhoE=r'$\rho_E$',gap=r'$\Delta\rho$',dS=r'Change in $\rho_S$',dE=r'Change in $\rho_E$',dGap=r'Change in $\Delta\rho$')[k]+' & '+' & '.join([ci(p.loc[i,k]) if (i,k) in p.index else 'Reference' for i in names])+r'\\')
put('component-values.tex','\n'.join(rows))
a=pd.read_csv(O/'raster.csv').set_index(['subset','measure'])
put('map-values.tex','\n'.join([name+' & '+' & '.join(ci(a.loc[(k,m)]) for k in ['all','exact','resized','within2'])+r'\\' for name,m in [('Tissue Dice','tissueDice'),('Positive Dice','posDice'),('Native change','nativeChange'),('Shared change','step3')]]))
put('primary-values.tex','\n'.join('\\newcommand{\\'+k+'}{'+v+'}' for k,v in [('primaryGap',q(p.loc[('Primary','gap'),'value'])),('primaryLo',q(p.loc[('Primary','gap'),'lo'])),('primaryHi',q(p.loc[('Primary','gap'),'hi']))]))
