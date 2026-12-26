"""Analyse one WSI at a time. No case barcodes in result tables."""
from source20 import *
from io import BytesIO
import numpy as np,pandas as pd
from PIL import Image
def init_models():
    global unet,hover,network,models,openslide
    dep=BASE/'lib' if (BASE/'lib').is_dir() else BASE.parent/'extension/vision'
    sys.path[:0]=[str(dep/'cache/packages'),str(dep),str(BASE.parent/'histology')]
    import network,models,openslide
    pt=BASE/'network_1800.pt'
    if not pt.exists():pt=BASE.parent/'histology/network_1800.pt'
    assert digest(pt)=='5eb8be80f752c6a5d4ecff1a08ee7df808234a973f5fecafad73d4d5fd0c32e7'
    unet=network.Net()
    unet.load_state_dict(models.torch.load(pt,map_location='cpu',weights_only=True))
    unet.eval()
    hover=models.cell_model()
def mapped(i,r,m,z):
    assert Path(r['file_name']).stem.lower()==Path(r['map']).stem.lower()
    key=r['file_name'][:12]
    raw=z.read(r['map'])
    a=np.array(Image.open(BytesIO(raw)).convert('RGB'))
    red,green,blue=a.transpose(2,0,1)
    t=(blue==0)&(red==255)
    l=green==0
    v=m.loc[key]
    counts={'tissue':int((blue!=255).sum()),'tumor':int(t.sum()),'lymph':int(l.sum()),'til':int((t&l).sum())}
    assert all(v[k]==n for k,n in counts.items()) and counts['tumor']>0
    pct=100*counts['til']/counts['tumor']
    assert abs(pct-100*v['til%'])<=0.0051 and np.isfinite(v['sTIL']) and v['sTIL']>=0
    return dict(code=f'S{i:02}',**counts,tumour_positive_pct=pct,source_pct=100*v['til%'],source_stromal_inflammatory_mm2=v['sTIL'])
def sample(i,f):
    cv=models.cv2
    with openslide.OpenSlide(str(f)) as w:
        mx,my=[float(w.properties['openslide.mpp-'+k]) for k in ['x','y']]
        assert .1<=min(mx,my) and max(mx,my)<=.6 and abs(mx-my)<.001
        W,H=w.dimensions
        # Even side lengths make the context and native centre exactly concentric.
        side=4*round(32/mx)
        ncol=W//side
        perm=np.random.default_rng(26122600+i).permutation(ncol*(H//side))
        fields=[];frames=[];uinputs=[];hinputs=[]
        for examined,ix in enumerate(perm,1):
            x,y=int(ix%ncol)*side,int(ix//ncol)*side
            img=np.asarray(w.read_region((x,y),0,(side,side)).convert('RGB'))
            wide=cv.resize(img,(256,256),interpolation=cv.INTER_AREA if side>=256 else cv.INTER_LINEAR)
            mask=wide.min(2)<215
            if mask.mean()<.7 or mask[96:160,96:160].mean()<.7:continue
            half=img[side//4:side*3//4,side//4:side*3//4]
            narrow=cv.resize(half,(256,256),interpolation=cv.INTER_AREA if len(half)>=256 else cv.INTER_LINEAR)
            fields.append(dict(code=f'S{i:02}',field=len(fields)+1,area_mm2=(side/4)**2*mx*my/1e6,coverage=mask.mean(),core_coverage=mask[96:160,96:160].mean()))
            uinputs.append(network.preprocess(wide))
            hinputs.append(narrow)
            frames.append((x,y))
            if len(fields)==48:break
        assert fields
        return dict(width=W,height=H,mpp_x=mx,mpp_y=my,side_px=side,examined=examined,accepted=len(fields),hover_upsampled=side<512),fields,frames,np.stack(uinputs),np.stack(hinputs)
def predict(i,meta,fields,coords,u,h):
    vis=[]
    for a in range(0,len(fields),4):
        with models.torch.inference_mode():
            seg=(unet(network.tensor(u[a:a+4])).sigmoid().numpy()>=.8)
        out=models.cells(hover,h[a:a+4])
        for j,(mask,inst) in enumerate(out):
            idx=a+j
            assert mask.shape==(164,164)
            valid=[v for v in inst.values() if np.all((np.asarray(v['centroid'])>=18)&(np.asarray(v['centroid'])<146))]
            nuclei=len(valid)
            inflammatory=sum(int(v['type']==2) for v in valid)
            fields[idx].update(nuclei=nuclei,inflammatory=inflammatory,unet_positive_pixels=int(seg[j,96:160,96:160].sum()))
            if idx<4:
                # The first four eligible fields are kept locally for review, with no filenames or IDs drawn on them.
                overlay=h[idx].copy()
                models.cv2.rectangle(overlay,(64,64),(191,191),(255,209,0),1)
                for v in valid:
                    xy=tuple(np.rint(np.array(v['centroid'])+46).astype(int))
                    models.cv2.circle(overlay,xy,4,(0,235,255) if v['type']==2 else (30,30,30),1)
                vis.append(np.concatenate([h[idx],overlay],axis=1))
    np.savez_compressed(C/f'view{i:02}.npz',vis=vis,xy=coords)
    df=pd.DataFrame(fields)
    assert df.field.is_unique and (df.inflammatory<=df.nuclei).all()
    area=df.area_mm2.sum()
    meta.update(area_mm2=area,nuclei=int(df.nuclei.sum()),inflammatory=int(df.inflammatory.sum()),
                field_inflammatory_mm2=df.inflammatory.sum()/area,
                unet_area_pct=100*df.unet_positive_pixels.sum()/(len(df)*4096),pass_technical=int(len(df)>=24))
    return df
def run(wait=False):
    records=inputs()
    m=pd.read_excel(C/'tcga_metadata.xlsx').set_index('caseid')
    assert m.index.is_unique
    with zipfile.ZipFile(C/'maps.zip') as z:
        ids=[mapped(i,r,m,z) for i,r in enumerate(records,1)]
    pd.DataFrame(ids).to_csv(R/'map_counts.csv',index=False)
    print('Map counts verified for',len(ids),'slides',flush=True)
    init_models()
    data=[];rows=[]
    for i,(r,meta) in enumerate(zip(records,ids),1):
        result=C/f'analysis{i:02}.json'
        if result.exists():
            d=json.loads(result.read_text())
            assert d['md5']==r['md5sum'] and d['run']==digest(Path(__file__))
            rows.append(d['row']);data.append(pd.DataFrame(d['fields']));continue
        start=time.time()
        while wait and not path(i,r).exists() and time.time()-start<900:time.sleep(2)
        if wait and not path(i,r).exists():
            print('Awaiting files, restart after download.',flush=True);return
        f=one(i,r)
        w,fields,coords,u,h=sample(i,f)
        meta.update(w);df=predict(i,meta,fields,coords,u,h)
        result.write_text(json.dumps(dict(md5=r['md5sum'],row=meta,fields=fields,run=digest(Path(__file__))),default=lambda x:x.item()))
        rows.append(meta);data.append(df)
        print('Rank',i,'fields',len(df),'nuclei',meta['nuclei'],'elapsed',round(time.time()-start,1),flush=True)
    r=pd.DataFrame(rows)
    pd.concat(data,ignore_index=True).to_csv(R/'fields.csv',index=False)
    r.to_csv(R/'slides.csv',index=False)
    print(r[['accepted','area_mm2','tumour_positive_pct','source_stromal_inflammatory_mm2','field_inflammatory_mm2','unet_area_pct']].describe().T.to_string())
    print(r[['examined','accepted','area_mm2','inflammatory','nuclei','hover_upsampled','pass_technical']].sum())
if __name__=='__main__':run('--wait' in sys.argv)
