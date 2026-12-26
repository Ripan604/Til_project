"""Plots from model output. Preserve the first sampled field in each arm of the first eligible slide."""
from models import torch,cache,root,cell_model,tissue_model,classes,cells
from probes import vit,normalize
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
navy,teal,plum,grid='#142F45','#006E70','#8B386A','#C1D3DE'
plt.rcParams.update({'pdf.fonttype':42,'font.size':8,'font.family':'DejaVu Sans','text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':grid,'axes.linewidth':.6})
out=root/'results'
def explain():
    df=pd.read_csv(cache/'fields.csv')
    key=df['sample'].iloc[0]
    x=np.load(cache/(key+'.npz'))
    ix=[np.where(x['pos']==k)[0][0] for k in (0,1)]
    rgb=x['raw'][ix]
    net=tissue_model()
    features=[]
    def save(_,inputs,outputs):
        features.append(outputs)
    net.layer4.register_forward_hook(save)
    ten=(torch.tensor(rgb).permute(0,3,1,2).float()/255).requires_grad_()
    logits=net(ten)
    top=logits.argmax(1)
    assert np.array_equal(top.numpy(),x['prob'][ix].argmax(1))
    grad,inp=torch.autograd.grad(logits[torch.arange(2),top].sum(),[features[0],ten])
    cam=(grad.mean((2,3),True)*features[0]).sum(1).relu().detach().numpy()
    sal=inp.abs().max(1).values.detach().numpy()
    v=vit()
    attn=v.blocks[-1].attn
    attn.fused_attn=False
    attn.attn_drop.register_forward_hook(save)
    with torch.inference_mode():v(normalize(rgb))
    attentions=features[-1][:,:,0,1:].mean(1).reshape(-1,14,14).numpy()
    preds=cells(cell_model(),x['cells'][ix])
    fig=plt.figure(figsize=(7.1,2.92))
    labels=['H&E context','Grad-CAM','Input gradient','ViT attention','Nuclei at centre']
    for j,lab in enumerate(labels):
        fig.text(.154+j*.186,.96,lab,fontsize=8.4,weight='bold',ha='center')
    for i,k in enumerate(ix):
        ax=[fig.add_axes([.065+j*.186,.495-i*.464,.177,.43]) for j in range(5)]
        for a in ax:a.set_axis_off()
        fig.text(.035,.73-i*.464,['Negative','Positive'][i],rotation=90,ha='center',va='center',color=[navy,teal][i],weight='bold',fontsize=8.5)
        ax[0].imshow(rgb[i])
        ax[0].add_patch(Rectangle((71,71),82,82,fill=False,edgecolor=navy,lw=.85))
        ax[0].plot([8,48],[210]*2,lw=2,color=navy)
        for a,vals in zip(ax[1:4],[cam[i],sal[i],attentions[i]]):
            a.imshow(vals,cmap='inferno',vmin=0,vmax=np.quantile(vals,.995),interpolation='bilinear')
        ax[1].text(.04,.05,classes[int(top[i])],fontsize=7.6,color='white',bbox=dict(facecolor=navy,pad=1,edgecolor='none'),transform=ax[1].transAxes)
        lab,info=preds[i]
        assert np.array_equal(lab,x['instances'][k])
        ax[4].imshow(x['cells'][k][46:210,46:210])
        for obj in info.values():
            pts=np.array(obj['contour'])
            pts=np.vstack((pts,pts[:1]))
            ax[4].plot(pts[:,0],pts[:,1],lw=.64,color='#ffff38' if obj['type']==2 else '#004b66')
        ax[4].plot([8,48],[155]*2,lw=2,color=navy)
        ax[4].set(xlim=(-.5,163.5),ylim=(163.5,-.5))
        print('arm',i,'sampled',k,classes[top[i]],len(info),sum(obj['type']==2 for obj in info.values()))
    fig.savefig(out/'fields.pdf',dpi=300,metadata={'CreationDate':None})
def matrix():
    cm=pd.read_csv(out/'validation_confusion.csv',index_col=0)
    scores=pd.read_csv(out/'validation_metrics.csv',index_col=0).loc[classes]
    fig=plt.figure(figsize=(7.15,3.43))
    a=fig.add_axes([.103,.06,.532,.76])
    rates=cm.values/cm.sum(1).values[:,None]
    a.imshow(rates,aspect='auto',cmap=LinearSegmentedColormap.from_list('teal',['#F1F6F8','#74BBC1',teal]),vmin=0,vmax=1)
    for i in range(9):
        for j in range(9):
            val=cm.iloc[i,j]
            a.text(j,i,f'{val:,}' if val else '·',color='white' if rates[i,j]>.63 else navy,ha='center',va='center',fontsize=8,weight='bold' if i==j else 'normal')
    a.set_xticks(range(9),classes)
    a.set_yticks(range(9),classes)
    a.xaxis.tick_top();a.tick_params(length=0)
    for edge in a.spines.values():edge.set_visible(False)
    fig.text(.01,.937,'A   Validation counts by predicted class',weight='bold',size=9.3)
    fig.text(.665,.937,'B   Class performance',weight='bold',size=9.3)
    for i,(lab,col) in enumerate(zip(['N','Precision','Recall','F1'],['support','precision','recall','f1-score'])):
        x=[.69,.80,.897,.973][i]
        fig.text(x,.846,lab,ha='center',fontsize=8)
        for j,k in enumerate(classes):
            v=scores.loc[k,col]
            s=f'{v:,.0f}' if not i else ('—' if i==1 and k=='BACK' else f'{v:.3f}')
            fig.text(x,.82-(j+.5)*.76/9,s,ha='center',va='center',fontsize=8,color=plum if j in [0,7] else navy)
    fig.text(.02,.44,'Reference class',rotation=90,ha='center',va='center',fontsize=8.3,weight='bold')
    fig.savefig(out/'confusion.pdf',dpi=300,metadata={'CreationDate':None})
def summary():
    df=pd.read_csv(cache/'fields.csv')
    d=pd.read_csv(out/'field_contrasts.csv').query("analysis=='all'").set_index('variable')
    fig=plt.figure(figsize=(7.13,2.79))
    fig.text(.005,.93,'A   Predicted tissue in 112 µm fields',weight='bold',size=9.1)
    fig.text(.58,.93,'B   Inflammatory nuclei per centre',weight='bold',size=9.1)
    a=fig.add_axes([.175,.157,.344,.64])
    b=fig.add_axes([.66,.157,.315,.64])
    order=['TUM','STR','LYM','DEB','MUS','NORM','MUC','ADI','BACK']
    for i,(col,c,label) in enumerate([('negative',navy,'Negative'),('positive',teal,'Positive')]):
        a.barh(np.arange(9)+.35*i-.175,d.loc[order,col],color=c,height=.31)
        fig.text(.17+.166*i,.835,'■  '+label,color=c)
    a.set(yticks=np.arange(9),yticklabels=['Tumour','Stroma','Lymphoid','Debris','Muscle','Mucosa','Mucus','Fat','Background'],xlabel='Mean of slide percentages')
    a.set_xlim(left=0);a.invert_yaxis()
    s=df.groupby(['rank','positive']).inflammatory.mean().unstack()
    for row in s.values:b.plot([0,1],row,'o-',color='#829BAC',lw=.95,markersize=3.5,alpha=.9)
    b.plot([0,1],s.mean().values,'D-',lw=1.65,color=plum,ms=5)
    b.set(xlim=(-.32,1.32),xticks=[0,1],xticklabels=['Negative','Positive'],ylim=(0,max(1,s.max().max()*1.07)))
    fig.text(.59,.835,'●  Slide',color=navy)
    fig.text(.73,.835,'◆  Overall mean',color=plum)
    for ax,axis in [(a,'x'),(b,'y')]:
        ax.set_axisbelow(True);ax.grid(axis=axis,color=grid,lw=.5)
        ax.tick_params(length=0,pad=3)
        for side in ['right','top']:ax.spines[side].set_visible(False)
    fig.savefig(out/'pilot.pdf',metadata={'CreationDate':None})
if __name__=='__main__':matrix();explain();summary()
