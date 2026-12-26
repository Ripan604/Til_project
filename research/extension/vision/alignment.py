"""Independent overview and detection-composition checks. See FOLLOWUP.md."""
from models import root,cache,cv2
import openslide,hashlib
from PIL import Image
import numpy as np,pandas as pd,json
from sklearn.metrics import roc_auc_score
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
import matplotlib
matplotlib.use("Agg")
out=root/'results'
src=root.parent/'slides/cache'
plt.rcParams.update({'pdf.fonttype':42,'font.size':8,'font.family':'DejaVu Sans','text.color':'#142F45'})
teal,navy,plum='#006E70','#142F45','#8B386A'
def plot(a,data,scale,mask):
    fig=plt.figure(figsize=(7.14,2.47))
    height,width=a.shape[:2]
    centers=data['loc'][:,:2]*scale
    pos=data['pos']
    print('example aspect',width/height)
    for j,(t,b) in enumerate([('A   Diagnostic slide',a),('B   Archived tissue mask',mask)]):
        left=.004+j*.334
        ax=fig.add_axes([left,.148,.315,.702])
        fig.text(left,.936,t,weight='bold',fontsize=8.2)
        ax.imshow(b,extent=(0,width,height,0),interpolation='nearest')
        for k,marker,c in [(0,'o',navy),(1,'^',plum)]:
            x,y=centers[pos==k].T
            ax.scatter(x,y,s=22,marker=marker,c=c,edgecolors='white',linewidths=.52)
        ax.set(xlim=(0,width),ylim=(height,0))
        ax.set_axis_off()
    fig.text(.008,.045,'●  Negative centre',color=navy)
    fig.text(.186,.045,'▲  Positive centre',color=plum)
    fig.text(.369,.045,'■  Tissue mask',color=teal)
    fig.text(.67,.936,'C   Concentric fields',weight='bold',fontsize=8.3)
    ax=fig.add_axes([.675,.165,.3,.697]);ax.set(xlim=(0,112),ylim=(0,112),aspect='equal')
    for s,c in [(112,navy),(64,'#478593'),(50,plum),(41,'#EEF4F6')]:
        ax.add_patch(Rectangle(((112-s)/2,(112-s)/2),s,s,color=c))
    ax.set_axis_off()
    for x,y,txt,c in [(56,98,'112 µm context','white'),(56,56,'41 µm\noutput',navy)]:
        ax.text(x,y,txt,color=c,ha='center',va='center',weight='bold',size=8)
    fig.text(.59,.045,'■  64 µm input',color='#397781')
    fig.text(.797,.045,'■  50 µm patch',color=plum)
    fig.savefig(out/'alignment.pdf',dpi=260,metadata={'CreationDate':None})
def main():
    cells=pd.read_csv(cache/'fields.csv')
    pairs=pd.read_csv(src/'pairs.csv')
    ids=[]
    auc=[]
    for i,row in pairs.iterrows():
        key=hashlib.sha256(row.slide.encode()).hexdigest()[:24]
        if key not in set(cells['sample']):continue
        ids.append(row.slide[:12])
        mask=np.array(Image.open(src/row['mask']).convert('RGB'))
        tissue=(mask[:,:,0]>0)|(mask[:,:,2]>0)
        h,w=tissue.shape
        with openslide.OpenSlide(src/row.slide) as s:
            j=s.level_count-1
            a=s.read_region((0,0),j,s.level_dimensions[j])
            rgb=np.array(Image.alpha_composite(Image.new('RGBA',a.size,'white'),a).convert('RGB'))
            step=int(500/float(s.properties['openslide.mpp-x']))/10
            scale=1/s.level_downsamples[j]
            a=rgb[:round(h*step*scale),:round(w*step*scale)]
        dark=255-cv2.resize(a,(w,h),interpolation=cv2.INTER_AREA).astype(float).mean(2)
        if len(ids)==1:
            t=np.zeros_like(mask)+251;t[tissue]=[130,195,198]
            plot(a,np.load(cache/(key+'.npz')),scale,t)
        auc.append([roc_auc_score(tissue.ravel(),x.ravel()) for x in (dark,dark[::-1,::-1])])
    auc=np.array(auc)
    d=pd.read_csv(root.parents[1]/'paired/cache/manual_paired.csv')
    used=d.patient_id.isin(ids)
    assert used.sum()==len(auc)==12
    sub=cells.groupby(['rank','positive'])[['nuclei','inflammatory']].sum()
    assert sub.nuclei.min()>0
    f=(100*sub.inflammatory/sub.nuclei).unstack()
    diff=(f[1]-f[0]).values
    rng=np.random.default_rng(314817)
    vals=rng.choice(diff,(10000,len(diff))).mean(1)
    g=cells.assign(is_stroma=cells.label.eq('STR')).groupby(['rank','positive']).is_stroma.mean().unstack()
    v=(g[1]-g[0]).values*100
    loo=(v.sum()-v)/(len(v)-1)
    r={'slides':len(ids),'median_pilot_score':float(d.TIL_pct[used].median()),'median_remaining_score':float(d.TIL_pct[~used].median()),
       'auc_median':np.median(auc,axis=0).tolist(),'auc_min':auc.min(0).tolist(),'auc_max':auc.max(0).tolist(),'original_higher':int(sum(auc[:,0]>auc[:,1])),
       'inflammatory_share_means':f.mean().tolist(),'inflammatory_difference':float(diff.mean()),'interval':np.percentile(vals,[2.5,97.5]).tolist(),'increases':int(sum(diff>0)),
       'stroma_loo_range':[float(min(loo)),float(max(loo))]}
    (out/'alignment.json').write_text(json.dumps(r,indent=2))
    print(r)
if __name__=='__main__':main()