"""Nominal raster audit. Run from the private research root. No linked outputs."""
from joint import *
import zipfile,io,hashlib
from PIL import Image
from scipy.ndimage import shift
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
plt.rcParams.update({'pdf.fonttype':42,'font.size':10})
C=Path('extension/slides/cache')
def pic(z,k):return np.asarray(Image.open(io.BytesIO(z.read(k))).convert('RGB')).transpose(2,0,1)
def headers(files):
    sys.path.insert(0,str(Path('extension/vision/cache/packages').resolve()))
    import openslide
    paths={f.stem:f for f in C.glob('*.svs')}
    for i,x in enumerate(json.loads(Path('pilot20/cache/local_only.json').read_bytes()),1):
        paths.setdefault(x['file_name'][:23],Path('pilot20/cache')/f'S{i:02}.svs')
    dims={}
    for k,f in sorted(paths.items()):
        if k not in files.index or not f.is_file():continue
        a=files.loc[k];assert f.stat().st_size==a.file_size
        h=hashlib.md5()
        with f.open('rb') as fd:
            for buf in iter(lambda:fd.read(2**20),b''):h.update(buf)
        assert h.hexdigest()==a.md5sum
        with openslide.OpenSlide(f) as s:
            x,y=[float(s.properties['openslide.mpp-'+i]) for i in ('x','y')]
            assert abs(x-y)<.001 and x>0
            dims[k]=(np.array(s.dimensions[::-1])*[y,x]/50,x,np.array(s.dimensions[::-1])*10/int(500/x))
    return dims
def overlap(a,b):
    i=np.sum(a&b);u=np.sum(a|b)
    p,q=a.mean(),b.mean();d=p+q-2*p*q
    return [2*i/(u+i) if u else np.nan,i/u if u else np.nan,1-(u-i)/a.size/d if d>0 else np.nan]
def sample(a,size):
    iy,ix=[np.floor((np.arange(t)+.5)*s/t).astype(int) for s,t in zip(a.shape,size)]
    return a[np.ix_(iy,ix)]
def preflight():
    m=pd.DataFrame(json.loads((C/'files.json').read_bytes())['data']['hits'])
    m=m[m.access=='open'].copy();m['key']=m.file_name.str[:23]
    m=m[m.key.str.endswith('-DX1')].set_index('key',verify_integrity=True)
    d=pd.read_csv('paired/cache/manual_paired.csv').set_index('patient_id',verify_integrity=True).sort_index()
    a=pd.read_excel('prognosis/cache/til.xlsx').query('Study=="COAD"').set_index('ParticipantBarcode',verify_integrity=True)
    a=a.loc[d.index];assert (a.Slide.str[:12]==d.index).all()
    z=zipfile.ZipFile(C/'saltz_coad.zip')
    dims=headers(m)
    frame=[]
    for i,row in a.iterrows():
        k=row.Slide
        assert z.namelist().count(k+'.png')==1 and k in m.index
        r,g,b=pic(z,k+'.png')
        assert not ((r>0)&(b>0)).any() and (g==0).all() and set(np.unique([r,b]))<={0,255}
        assert (r>0).sum()==row['Number of TIL Patches'] and abs(100*(r>0).sum()/((r+b)>0).sum()-row.til_percentage)<1e-8
        frame.append(dict(id=i,key=k,site=i[5:7],score=row.til_percentage,size=m.loc[k].file_size,used=k in dims,
            fit=k in dims and np.max(abs(dims[k][2]-r.shape))<2))
    return m,d,a,z,dims,pd.DataFrame(frame)
def main():
    files,d,a,z,dims,frame=preflight()
    print('Frame, calibrated screened and shape passed',len(frame),frame.used.sum(),frame.fit.sum(),flush=True)
    meta=pd.read_excel('replication/cache/tcga_metadata.xlsx').set_index('caseid',verify_integrity=True)
    w=zipfile.ZipFile('replication/cache/maps.zip')
    names=[k for k in w.namelist() if k.endswith('.png') and 'MACOSX' not in k and '/tumor_til_map/' in k]
    namesBy={Path(k).name[:23]:k for k in names};assert len(namesBy)==len(names)==347
    rows=[];masks=[];meas=[];abc=[]
    for i in sorted(d.index.intersection(meta.index)):
        k=a.loc[i].Slide;path=namesBy[k];filename=files.loc[k].file_name
        r,g,b=pic(w,path)
        T=b!=255;P=g==0;U=(b==0)&(r==255)
        valid=((r==255)&(g==255)&(b==255))|((r==192)&(g==192)&(b==192))|(U&((g==0)|(g==255)))|((r==200)&(g==0)&(b==0))
        assert valid.all() and not (P&~T).any()
        assert np.array_equal([T.sum(),U.sum(),P.sum(),(P&U).sum()],meta.loc[i,['tissue','tumor','lymph','til']].to_numpy())
        s,_,n=pic(z,k+'.png');A=sample((s+n)>0,T.shape);B=sample(s>0,T.shape)
        D=T&A;H=D&U
        assert D.any() and H.any() and A.any()
        a1,a2=overlap(A,T)[:2];b1,b2,b3=overlap(B[D],P[D]);c1,c2,c3=overlap(B[H],P[H])
        row=dict(tissueDice=a1,tissueIoU=a2,posDice=b1,posIoU=b2,kappa=b3,tumourDice=c1,tumourIoU=c2,tumourKappa=c3,
                 outside=(P&~U).sum()/P.sum() if P.any() else np.nan)
        for lab,fun in [('flipX',np.fliplr),('flipY',np.flipud)]+[(key,lambda x,h=h:shift(x,h,order=0,cval=0)) for key,h in zip(['up','down','left','right'],[(-1,0),(1,0),(0,-1),(0,1)])]:
            f=fun(A);e=f&T
            row[lab+'T']=overlap(f,T)[0];row[lab+'P']=overlap(fun(B)[e],P[e])[0] if e.any() else np.nan
        rows.append(row);masks.append((A.astype('int8')+T*2,(B.astype('int8')+P*2)*D))
        meas.append([d.loc[i].stromal_grade,d.loc[i].TIL_grade,d.loc[i].TIL_pct,100*B[A].mean(),100*B[D].mean(),100*P[D].mean(),100*P[T].mean()])
        abc.append(dict(exact=s.shape==T.shape,within2=np.max(abs(np.array(s.shape)/T.shape-1))<=.02,
                        diffY=s.shape[0]-T.shape[0],diffX=s.shape[1]-T.shape[1],samefile=Path(path).stem==Path(filename).stem,ws=k in dims,
                        pitch=dims[k][1] if k in dims else np.nan,
                        saltzerr=max(abs(dims[k][0]-s.shape)) if k in dims else np.nan,zhangerr=max(abs(dims[k][0]-T.shape)) if k in dims else np.nan))
    assert len(rows)==324
    stats=pd.DataFrame(rows);geo=pd.DataFrame(abc)
    print(geo[['exact','within2','samefile','ws']].sum(),geo[['diffY','diffX','pitch','saltzerr','zhangerr']].agg(['min','max']),flush=True)
    geo.astype(float).agg(['count','min','max','sum']).to_csv(O/'geometry.csv')
    geo.groupby(['diffY','diffX']).size().rename('count').to_csv(O/'shape_counts.csv')
    fields=['nativeSaltz','resizedSaltz','commonSaltz','commonZhang','nativeZhang']
    seed=26122614;results=[]
    for subset,idx in {'all':np.ones(len(rows),bool),'exact':geo.exact,'resized':~geo.exact,'within2':geo.within2}.items():
        if not sum(idx):continue
        for key in stats.columns:
            vals=stats.loc[idx,key].dropna().to_numpy()
            if not len(vals):continue
            q=np.quantile(vals,[.25,.5,.75])
            rng=np.random.default_rng(seed)
            boot=np.median(vals[rng.integers(len(vals),size=(10000,len(vals)))],axis=1)
            results.append(dict(subset=subset,n=len(vals),missing=sum(idx)-len(vals),measure=key,value=q[1],q1=q[0],q3=q[2],lo=np.quantile(boot,.025),hi=np.quantile(boot,.975),valid=len(boot)))
        x=np.array(meas)[idx]
        if len(x)<10:continue
        gap=compute(x,seed)[:,:,2]
        for v,name in zip(np.c_[gap,np.diff(gap,axis=1),gap[:,-1]-gap[:,0]].T,fields+['step'+str(i) for i in range(1,5)]+['nativeChange']):
            results.append(dict(subset=subset,n=len(x),missing=0,measure=name,value=v[0],lo=np.quantile(v[1:],.025),hi=np.quantile(v[1:],.975),valid=len(v)-1))
    pd.DataFrame(results).to_csv(O/'raster.csv',index=False)
    fig,axs=plt.subplots(2,3,figsize=(7.25,3.65),gridspec_kw={'wspace':.09,'hspace':.10})
    for j,p in enumerate([.25,.50,.75]):
        k=(stats.posDice-stats.posDice.quantile(p)).abs().idxmin()
        for h in range(2):
            ax=axs[h,j];ax.imshow(masks[k][h],cmap=ListedColormap(['#f5f6f6','#c65a06','#0984ac','#342951']),vmin=0,vmax=3,interpolation='nearest')
            ax.set_xticks([]);ax.set_yticks([])
            for sp in ax.spines.values():sp.set_visible(False)
            if not h:ax.set_title(f'Q{j+1}    Dice {stats.posDice[k]:.3f}',size=10)
            if not j:ax.set_ylabel(['Tissue','Positive'][h],size=10)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(['#c65a06','#0984ac','#342951'],['Saltz only','Zhang only','Both'])],loc='lower center',frameon=False,ncol=3)
    fig.subplots_adjust(bottom=.14,top=.89,right=.99,left=.06)
    (O.parent/'manuscript/figures').mkdir(exist_ok=True)
    fig.savefig(O.parent/'manuscript/figures/overlay.pdf',dpi=420)
if __name__=='__main__':main()
