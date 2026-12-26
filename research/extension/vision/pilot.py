"""Reproduce controlled sampling, tissue classification, cell checks, and site-level contrasts.
The clinical unit is the slide (one per patient). Cache stays local. See PLAN_IMAGE.md.
"""
from models import root,cache,tissue_model,tissue,cell_model,cells,classes
import csv, cv2, openslide, hashlib, sys
import numpy as np,pandas as pd
from PIL import Image
from pathlib import Path
src=root.parent/'slides/cache'
out=root/'results';out.mkdir(exist_ok=True)
def center_patch(s,cx,cy,width,sz):
    box=(cx-width//2,cy-width//2)
    rgb=np.asarray(s.read_region(box,0,(width,width)).convert('RGB'))
    return cv2.resize(rgb,(sz,sz),interpolation=cv2.INTER_AREA if width>=sz else cv2.INTER_LINEAR)
def sample(row):
    seed=int(hashlib.sha256(Path(row['slide']).name.encode()).hexdigest()[:8],16)
    rng=np.random.default_rng(seed)
    a=np.asarray(Image.open(src/row['mask']).convert('RGB'))
    with openslide.OpenSlide(src/row['slide']) as s:
        mpp=float(s.properties['openslide.mpp-x'])
        assert abs(float(s.properties['openslide.mpp-y'])-mpp)<0.001
        w,h=s.dimensions;pw=int(500/mpp)
        assert abs(10*w/pw-a.shape[1])<2 and abs(10*h/pw-a.shape[0])<2
        width=round(112/mpp)
        candidates=[rng.permutation(np.argwhere(a[:,:,channel]==255)).tolist() for channel in (2,0)]
        counts=[len(g) for g in candidates]
        # Fast fail when the only possible positive cannot pass identical coverage QC.
        if counts[1]==1:
            y,x=candidates[1][0]
            top=center_patch(s,int(1+(x+.5)*pw/10),int(1+(y+.5)*pw/10),width,224)
            if (top.min(axis=2)<215).mean()<.50:
                print('No eligible positive field after tissue QC',flush=True)
                return None
        selected=[[],[]];centers=[]
        # Alternate the two classes and use the same QC in each arm.
        for i in range(12):
            for k in rng.permutation(2):
                while candidates[k]:
                    y,x=candidates[k].pop()
                    cx=int(1+(x+.5)*pw/10);cy=int(1+(y+.5)*pw/10)
                    if cx-width//2<0 or cy-width//2<0 or cx+width-width//2>w or cy+width-width//2>h:continue
                    if any(abs(cx-u)<width and abs(cy-v)<width for u,v in centers):continue
                    rgb=center_patch(s,cx,cy,width,224)
                    coverage=(rgb.min(axis=2)<215).mean()
                    if coverage<.50:continue
                    other=center_patch(s,cx,cy,round(64/mpp),256)
                    centers.append((cx,cy))
                    selected[k].append((cx,cy,coverage,rgb,other))
                    break
            if min(map(len,selected))<i+1:break
        n=min(map(len,selected))
        print('MPP',mpp,'available',counts,'paired fields',n,flush=True)
        if n==0:return None
        entries=selected[0][:n]+selected[1][:n]
        return np.stack([e[3] for e in entries]),np.stack([e[4] for e in entries]),np.array([e[:3] for e in entries]),np.repeat([0,1],n),mpp
def run():
    paths=list(csv.DictReader(open(src/'pairs.csv',encoding='utf-8-sig')))
    assert len(paths)<=13 and len({r['slide'] for r in paths})==len(paths)
    arrays=[]
    cnn=hover=None
    for rank,row in enumerate(paths):
        name=hashlib.sha256(row['slide'].encode()).hexdigest()[:24]
        f=cache/(name+'.npz')
        if not f.exists():
            batch=sample(row)
            if batch is None:continue
            a,b,loc,pos,mpp=batch
            if cnn is None:cnn=tissue_model();hover=cell_model()
            prob=tissue(cnn,a)
            outputs=[]
            for j in range(0,len(b),4):outputs+=cells(hover,b[j:j+4])
            nuclei=np.array([np.bincount([entry['type'] for entry in info.values()],minlength=6) for _,info in outputs])
            instances=np.stack([maps for maps,_ in outputs]).astype(np.uint16)
            np.savez_compressed(f,prob=prob,loc=loc,pos=pos,mpp=mpp,nuclei=nuclei,raw=a,cells=b,instances=instances)
        data=np.load(f)
        loc=data['loc'];pos=data['pos'];nuclei=data['nuclei'];prob=data['prob']
        assert len(pos)>0 and pos.sum()*2==len(pos)
        g=pd.DataFrame(dict(sample=name,rank=rank,field=np.arange(len(pos)),positive=pos,coverage=loc[:,2],mpp=float(data['mpp']),
                            label=np.array(classes)[prob.argmax(1)],max_prob=prob.max(1),prob_STR=prob[:,7],
                            nuclei=nuclei.sum(1),inflammatory=nuclei[:,2],connective=nuclei[:,3]))
        arrays.append(g)
    df=pd.concat(arrays,ignore_index=True)
    df.to_csv(cache/'fields.csv',index=False)
    print(pd.crosstab(df.label,df.positive))
    summarise(df)
def summarise(d):
    rng=np.random.default_rng(411289)
    counts=pd.crosstab(d.label,d.positive).reindex(classes,fill_value=0)
    counts.columns=['negative_n','positive_n']
    counts.to_csv(out/'tissue_counts.csv')
    ds=d.groupby('rank').agg(fields=('label','size'),mpp=('mpp','first'))
    pd.DataFrame([dict(slides=len(ds),fields=len(d),min_per_slide=ds.fields.min(),max_per_slide=ds.fields.max(),
                       min_mpp=ds.mpp.min(),max_mpp=ds.mpp.max(),nuclei=d.nuclei.sum(),inflammatory=d.inflammatory.sum())]).to_csv(out/'sample.csv',index=False)
    for v in classes:d[v]=d.label.eq(v).astype(float)*100
    d['prob_STR']*=100
    rows=[]
    def compare(sub,key,analysis):
        ab=sub.groupby(['rank','positive'])[key].mean().unstack().dropna()
        gap=(ab[1]-ab[0]).values
        if not len(gap):return
        idx=rng.integers(0,len(gap),size=(10000,len(gap)))
        lo,hi=np.percentile(gap[idx].mean(1),[2.5,97.5])
        rows.append(dict(analysis=analysis,variable=key,slides=len(ab),negative=ab[0].mean(),positive=ab[1].mean(),gap=gap.mean(),lo=lo,hi=hi,positive_slides=sum(gap>0),negative_slides=sum(gap<0),ties=sum(gap==0)))
    for key in classes+['nuclei','inflammatory','connective','prob_STR']:compare(d,key,'all')
    compare(d[d.label!='BACK'],'STR','exclude_background')
    for key in ['STR','LYM','inflammatory']:compare(d[d['rank'].isin(ds.index[ds.fields==24])],key,'full_quota')
    a=pd.DataFrame(rows);a.to_csv(out/'field_contrasts.csv',index=False)
    print(a.round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
