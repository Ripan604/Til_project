"""Vector figure of 3 × 3 external confusion counts and marginal stroma metrics."""
from pathlib import Path
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
folder=Path(__file__).resolve().parent
out=folder/'results'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'text.color':'#15344A','axes.labelcolor':'#15344A','xtick.color':'#15344A','ytick.color':'#15344A'})
def show():
    fig=plt.figure(figsize=(7.1,2.15))
    cmaps=[LinearSegmentedColormap.from_list('M',['#F2F5F7','#09767A']),LinearSegmentedColormap.from_list('N',['#F9F5F2','#9F4A24'])]
    edge=['#036970','#954321']
    abbr=['Stroma','Tumour','Other']
    labs=['Kather','DenseNet']
    long=['ResNet-18','DenseNet-121']
    for j,k in enumerate(labs):
        x0=.063+.255*j
        a=fig.add_axes([x0,.252,.191,.626])
        df=pd.read_csv(out/(k+'_Finland.csv'),index_col=0)
        assert df.index.tolist()==['Stroma','Tumor','Other']
        counts=df.values
        pct=counts/counts.sum(1,keepdims=True)
        a.imshow(pct,cmap=cmaps[j],vmin=0,vmax=1,aspect='auto')
        for y in range(3):
            for x in range(3):
                v=pct[y,x]
                color='white' if v>.68 else '#15344A'
                a.text(x,y-.14,f'{counts[y,x]:,}',va='center',ha='center',fontsize=8.4,fontweight='bold',color=color)
                a.text(x,y+.19,f'{100*v:.1f}%',va='center',ha='center',fontsize=6.7,color=color)
                a.add_patch(Rectangle((x-.5,y-.5),1,1,edgecolor='white',facecolor='none',lw=1))
        a.set(xticks=np.arange(3),xticklabels=abbr,yticks=np.arange(3),yticklabels=abbr,xlabel='Predicted class')
        a.tick_params(length=0,pad=1.6,labelsize=6.55)
        for spine in a.spines.values():spine.set_visible(False)
        a.set_title('('+('a' if j==0 else 'b')+') '+long[j]+'   ·   Finland',fontsize=7.35,fontweight='bold',pad=5,loc='left')
    a=fig.add_axes([.692,.252,.292,.626])
    raw=pd.read_csv(out/'patch_performance.csv').query("method=='Raw'").set_index('model')
    fin=pd.read_csv(out/'external.csv').set_index('model')
    a.set(xlim=(0,1),ylim=(-.5,3.5),xticks=[0,.25,.5,.75,1],xticklabels=[0,25,50,75,100],yticks=[3,2,1,0],yticklabels=['CRC-VAL precision','Finland precision','CRC-VAL recall','Finland recall'])
    a.set_title('(c) Stroma classification (%)',fontsize=7.35,fontweight='bold',pad=5,loc='left')
    a.set_axisbelow(True);a.grid(axis='x',lw=.5,color='#D7DEE2')
    a.axvline(.75,color='#627586',ls='--',lw=.8)
    a.axhspan(-.5,1.5,color='#F1F4F6',zorder=-3)
    a.spines['left'].set_visible(False)
    a.spines['bottom'].set_color('#8B9BA9')
    a.tick_params(length=0,pad=2,labelsize=6.8)
    for y,(source,f) in zip([3,2,1,0],[(raw,'precision'),(fin,'precision'),(raw,'recall'),(fin,'recall')]):
        for j,k in enumerate(labs):
            x,lo,hi=[source.loc[k,f+s] for s in ('','_lo','_hi')]
            yy=y+(.17 if j==0 else -.17)
            a.errorbar(x,yy,xerr=np.array([[x-lo],[hi-x]]),fmt='o' if j==0 else 's',ms=3.3,capsize=2,lw=.9,color=edge[j])
            left=x>=.72
            a.text(lo-.028 if left else hi+.028,yy,f'{100*x:.1f}',va='center',ha='right' if left else 'left',fontsize=6.7,color=edge[j])
    a.legend([Line2D([0],[0],marker=m,color=c,linestyle='',markersize=4) for c,m in zip(edge,'os')],long,loc='upper center',bbox_to_anchor=(.5,-.10),ncol=2,frameon=False,fontsize=6.7,columnspacing=.6,handletextpad=.15)
    fig.savefig(out/'transfer.pdf',bbox_inches='tight',pad_inches=.025,metadata={'CreationDate':None})
    fig.savefig(folder/'cache/transfer.png',bbox_inches='tight',pad_inches=.025,dpi=176)
if __name__=='__main__':show()
