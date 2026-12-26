"""TCGA pilot readout on annotated Lizard DigestPath regions. See PLAN.md. No images saved."""
from pathlib import Path
import zipfile,io,sys,hashlib
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent
OUT=P/'results'
SEED=26122636
def pairs(a,b,r):
    d=cdist(a,b)
    # At most min(m,n)*r total valid cost. One invalid edge must cost more than that.
    ii,jj=linear_sum_assignment(np.where(d<=r,d,(min(d.shape)+1)*(r+1)))
    valid=d[ii,jj]<=r
    return ii[valid],jj[valid]
def counts(p,t,ref,y,r):
    i,j=pairs(p,ref,r)
    m=y[j[t[i]==2]]
    return dict(pred=len(p),ref=len(y),matched=len(i),inflammatory=int((t==2).sum()),lymph=int((y==3).sum()),
                immune=int(np.isin(y,[1,3,4,5]).sum()),tp=int((m==3).sum()),plasma=int((m==4).sum()),
                gran=int(np.isin(m,[1,5]).sum()),epithelial=int((m==2).sum()),connective=int((m==6).sum()),
                no_pair=int((t==2).sum()-len(m)))
def infer(zpath):
    device='cuda' if '--cuda' in sys.argv else 'cpu'
    if device=='cuda':
        import torch,torchvision
        torch.backends.cudnn.allow_tf32=False
        torch.backends.cuda.matmul.allow_tf32=False
        torch.backends.cudnn.deterministic=True
        torch.backends.cudnn.benchmark=False
    sys.path.insert(0,str(P.parent/'pilot20'))
    import run20 as run
    assert run.digest(zpath)=='8ec75bcdfade3f14a9db6d4c6a40fb43eb77e9ce265608c84579de41347fb97e'
    run.init_models()
    run.models.device=device
    run.hover.to(device)
    run.unet.to(device)
    cv=run.models.cv2
    run.models.torch.set_num_threads(4)
    rows=[]
    with zipfile.ZipFile(zpath) as z:
        names={Path(v).stem:v for v in z.namelist() if v.endswith('.png')}
        labels={Path(v).stem:v for v in z.namelist() if v.endswith('.mat')}
        assert len(names)==238 and names.keys()==labels.keys()
        regions=sorted(n for n in names if n.startswith('dpath_'))
        assert len(regions)==69
        seen=set()
        for k,key in enumerate(regions,1):
            im=cv.imdecode(np.frombuffer(z.read(names[key]),np.uint8),cv.IMREAD_COLOR)[:,:,::-1].copy()
            sig=hashlib.sha256(im).hexdigest()
            assert sig not in seen
            seen.add(sig)
            mat=loadmat(io.BytesIO(z.read(labels[key])))
            ins=mat['inst_map'].astype('int32')
            assert ins.shape==im.shape[:2]
            ids=mat['id'].astype(int).ravel()
            y=mat['class'].ravel().astype(int)
            assert len(y)==len(ids) and set(y)<=set(range(1,7))
            yy,xx=np.nonzero(ins)
            lab=ins[yy,xx]
            n=np.bincount(lab)
            assert np.array_equal(np.flatnonzero(n),np.sort(ids)) and min(ids)>0
            center=np.stack([np.bincount(lab,weights=a)[ids]/n[ids] for a in [xx,yy]],axis=1)
            lut=np.zeros(int(ins.max())+1,dtype=np.uint8);lut[ids]=y
            blocks=[];total=0
            for a in range(0,im.shape[0]-255,256):
                for b in range(0,im.shape[1]-255,256):
                    total+=1
                    image=im[a:a+256,b:b+256]
                    tissue=image.min(2)<215
                    if tissue.mean()<.7 or tissue[96:160,96:160].mean()<.7:continue
                    input2=cv.resize(image[64:192,64:192],(256,256),interpolation=cv.INTER_LINEAR)
                    # Continuous pixel-edge coordinates. Native pixel j has centre j+0.5.
                    c=center+0.5-np.array([b+96,a+96])
                    ok=((c>=0)&(c<64)).all(1)
                    mask=lut[ins[a+96:a+160,b+96:b+160]]==3
                    blocks.append((image,input2,c[ok],y[ok],mask))
            rec={r:dict(region=k,radius=r,windows=total,cores=len(blocks),pixels=4096*len(blocks),
                      up=0,ut=0,overlap=0,**counts(np.empty((0,2)),np.array([]),np.empty((0,2)),np.array([]),r)) for r in [4,6,8]}
            for a in range(0,len(blocks),4):
                batch=blocks[a:a+4]
                u=np.stack([run.network.preprocess(b[0]) for b in batch])
                with run.models.torch.inference_mode():
                    seg=run.unet(run.network.tensor(u).to(device)).sigmoid().cpu().numpy()>=.80
                h=run.models.cells(run.hover,np.stack([b[1] for b in batch]))
                for (_,_,ref,yc,mask),us,(m,instances) in zip(batch,seg,h,strict=True):
                    assert m.shape==(164,164)
                    ok=[v for v in instances.values() if np.all((np.asarray(v['centroid'])>=18)&(np.asarray(v['centroid'])<146))]
                    p=(np.array([v['centroid'] for v in ok]).reshape((-1,2))-18+.5)/2
                    t=np.array([int(v['type']) for v in ok])
                    us=us[96:160,96:160];assert us.shape==mask.shape==(64,64)
                    for r,d in rec.items():
                        d['up']+=int(us.sum());d['ut']+=int(mask.sum());d['overlap']+=int((mask&us).sum())
                        for col,x in counts(p,t,ref,yc,r).items():d[col]+=x
            rows+=list(rec.values())
            print('Region',k,'of',len(regions),len(blocks),'accepted',flush=True)
    pd.DataFrame(rows).to_csv(OUT/'regions.csv',index=False)
def scores(df):
    a=df['inflammatory']
    broad=df.tp+df.plasma+df.gran
    return pd.DataFrame(dict(nuclear_match_fraction=df.matched/df.ref,lymph_precision=df.tp/a,lymph_recall=df.tp/df.lymph,
          lymph_F1=2*df.tp/(a+df.lymph),immune_precision=broad/a,immune_recall=broad/df.immune,immune_F1=2*broad/(a+df.immune),
          pixel_precision=df.overlap/df.up,pixel_recall=df.overlap/df.ut,Dice=2*df.overlap/(df.up+df.ut),
          area_ref_pct=100*df.ut/df.pixels,area_est_pct=100*df.up/df.pixels,bias_pp=100*(df.up-df.ut)/df.pixels))
def estimate(d):
    assert len(d)==207 and (d.cores<=d.windows).all() and (d.pixels==d.cores*4096).all()
    assert (d.inflammatory==d[['tp','gran','plasma','epithelial','connective','no_pair']].sum(1)).all()
    assert ((d.tp<=d.lymph)&(d.inflammatory<=d.pred)&(d.matched<=d.ref)&(d.matched<=d.pred)).all()
    assert (d.groupby('region')[['cores','pred','ref','lymph','immune','up','ut','overlap']].nunique()==1).all().all()
    idx=np.random.default_rng(SEED).integers(0,69,(10000,69))
    res=[]
    for r,sub in d.groupby('radius'):
        assert sub.region.tolist()==list(range(1,70))
        p=sub.drop(columns=['region','radius'])
        draw=np.vstack([p.sum().values]+[p.values[i].sum(axis=1) for i in np.split(idx,20)])
        tab=scores(pd.DataFrame(draw,columns=p.columns));assert np.isfinite(tab).all().all()
        for col in tab:
            a=tab[col].values;lo,hi=np.quantile(a[1:],[.025,.975])
            res.append(dict(radius=r,metric=col,estimate=a[0],low=lo,high=hi))
    return pd.DataFrame(res)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions')
    if '--dest' in sys.argv:OUT=Path(sys.argv[sys.argv.index('--dest')+1]).resolve()
    OUT.mkdir(exist_ok=True)
    if '--infer' in sys.argv:infer(Path(sys.argv[sys.argv.index('--infer')+1]))
    d=pd.read_csv(OUT/'regions.csv')
    summary=estimate(d)
    if '--infer' in sys.argv:summary.to_csv(OUT/'cell_metrics.csv',index=False)
    pd.testing.assert_frame_equal(summary,pd.read_csv(OUT/'cell_metrics.csv'),atol=1e-12,rtol=0)
    print(d[d.radius==6].drop(columns=['radius','region']).sum())
    print(summary[summary.radius==6].round(5).to_string(index=False))
    print('All regional totals and 39 uncertainty estimates checked.')

