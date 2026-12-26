"""Vector figures built only from aggregate results. Run from any directory."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':8.65,'font.family':'DejaVu Sans','pdf.fonttype':42,
 'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
 'axes.edgecolor':'#9aadb9','axes.titleweight':'bold','xtick.color':'#415868','ytick.color':'#243c50',
 'axes.labelcolor':'#243c50','text.color':'#132f44','axes.unicode_minus':True})
u=Path(__file__).resolve().parent
dest=u/'paper/figures'
dest.mkdir(exist_ok=True,parents=True)
def read(s):return pd.read_csv(u/(s+'.csv'))
ink,teal,wine,gold='#183954','#006D70','#85446A','#995000'
def save(fig,s):
    fig.savefig(dest/(s+'.pdf'),bbox_inches='tight',pad_inches=.05,metadata={'CreationDate':None})
    plt.close(fig)
def comparison():
    a=read('results/phenotype_pairs')
    b=read('results/rna_gap')
    fig=plt.figure(figsize=(7.12,2.33))
    for i,(d,labs,null,limits,ticks,title,xlabel) in enumerate([
        (a,['Inflamed vs excluded, AI','Stromal grade','Epithelial grade','Excluded vs desert, AI','Inflamed vs desert, AI'],.5,(.38,.83),[.4,.5,.6,.7,.8],'A   Immune phenotype  ·  189 patients','Probability of a higher value'),
        (b,b.marker,0,(-.034,.319),[0,.1,.2,.3],'B   Bulk RNA  ·  391 patients','AI gap minus gene gap')]):
        ax=fig.add_axes([.246 if i==0 else .675,.20,.223 if i==0 else .246,.675])
        for y,(_,r) in enumerate(d.iterrows()):
            c=(teal if y in [0,3,4] else ink) if i==0 else wine
            if y%2==0:ax.axhspan(y-.45,y+.45,facecolor='#f0f5f8',zorder=-2)
            ax.plot([r.lo,r.hi],[y,y],c=c,lw=1.6)
            ax.scatter(r.estimate,y,s=31,color=c,marker=('D' if i else 'o' if c!=ink else 's'),edgecolors='white',lw=.5,zorder=4)
            ax.text(1.03,y,f'{r.estimate:.3f}',va='center',transform=ax.get_yaxis_transform(),color=c)
        ax.axvline(null,ls='--',lw=1,c='#657480',zorder=-1)
        ax.set(xlim=limits,ylim=(4.6,-.6),xticks=ticks,yticks=range(5),yticklabels=labs,xlabel=xlabel)
        ax.tick_params(axis='y',length=0,pad=5)
        ax.tick_params(axis='x',length=2)
        fig.text(.012 if i==0 else .56,.936,title,fontsize=9.45,weight='bold')
    save(fig,'comparators')
def noise():
    d=read('results/error_grid')
    fig,axs=plt.subplots(1,2,figsize=(6.94,2.35),sharey=True)
    for j,(ax,(label,qs,qe)) in enumerate(zip(axs,[('A   Errors in stromal grade only','qS','qE'),('B   Errors in epithelial grade only','qE','qS')])):
        ax.grid(axis='y',lw=.5,color='#d8e1e5')
        ax.axhline(0,c=ink,lw=.9)
        for m,c,mk in zip(['up','down','symmetric'],[gold,wine,teal],['^','v','o']):
            z=d[(d.S_channel==m)&(d.E_channel==m)&(d[qe]==0)]
            x=z[qs].to_numpy()*100
            if m=='symmetric':ax.fill_between(x,z.low.to_numpy(),z.high.to_numpy(),color=teal,alpha=.14,lw=0)
            ax.plot(x,z.gap,marker=mk,lw=1.4,color=c,ms=3.8,label=m.capitalize())
        ax.set(xlim=(-1,51),ylim=(-.10,.335),xlabel='Attempted change (%)',xticks=range(0,51,10))
        ax.set_title(label,loc='left',fontsize=9,pad=8)
        ax.tick_params(length=0,pad=4)
    axs[0].set_ylabel('Correlation difference')
    axs[1].legend(ncol=1,frameon=False,loc='lower left',fontsize=8)
    fig.subplots_adjust(wspace=.10)
    save(fig,'grading-error')
def finland():
    fig=plt.figure(figsize=(7,2.24))
    for j,(name,l) in enumerate([('Kather','A   ResNet-18'),('DenseNet','B   DenseNet-121 + linear head')]):
        a=fig.add_axes([.105+j*.51,.19,.345,.66])
        v=pd.read_csv(u/f'imaging/results/{name}_Finland.csv',index_col=0).to_numpy()
        ax=a.imshow(v/v.sum(1)[:,None],vmin=0,vmax=1,cmap=mpl.colors.LinearSegmentedColormap.from_list('cm',['#f0f5f7',teal,ink]),aspect='auto')
        for (i,k),x in np.ndenumerate(v):
            a.text(k,i,str(x),ha='center',va='center',color='white' if x/v[i].sum()>.35 else ink,weight='bold')
        a.set(xticks=range(3),yticks=range(3),xticklabels=['Stroma','Tumour','Other'],yticklabels=['Stroma','Tumour','Other'],xlabel='Predicted tissue')
        a.tick_params(length=0)
        a.spines['bottom'].set_visible(False)
        a.set_title(l,loc='left',fontsize=9,pad=7)
    fig.text(.001,.52,'Reference',rotation=90,va='center')
    save(fig,'finland')
def measures():
    d=read('imaging/results/patch_performance')
    assert len(d)==6
    e=read('imaging/results/external')
    def pair(r,c):return f'{r[c]*100:.1f} ({100*r[c+"_lo"]:.1f}--{100*r[c+"_hi"]:.1f})'
    names={'Kather':'ResNet','DenseNet':'DenseNet'}
    lines=[]
    for _,r in d.iterrows():
        lines.append(f"{names[r.model]} & {r.method} & {pair(r,'precision')} & {pair(r,'recall')} & {r.bg_correct} & {r.muscle_to_stroma} & {r.macro_F1:.3f} & {r.unchanged*100:.1f}"+r"\\")
    lines+=[r'\midrule']
    for _,r in e.iterrows():
        lines.append(f"{names[r.model]} & Finland & {pair(r,'precision')} & {pair(r,'recall')} & --- & --- & {r.macro_F1:.3f} & ---"+r"\\")
    (dest.parent/'patch-rows.tex').write_text('\n'.join(lines)+'\n',encoding='utf8')
if __name__=='__main__':comparison();noise();finland();measures()

