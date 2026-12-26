"""Post hoc sensitivity of two image measurements. Reads coded summary files only.

From the archive root run
    python -B research/pathology/robustness/robustness.py
This recomputes and checks estimates. Use --out PATH for another set of tables.
"""
from pathlib import Path
import argparse, csv,hashlib,io,sys
import numpy as np
from scipy.stats import rankdata,spearmanr
HERE=Path(__file__).resolve().parent
B=10000

def read(q):
    with q.open(newline="",encoding="utf-8-sig") as f:return list(csv.DictReader(f))
def encode(rows):
    out=io.StringIO(newline="")
    w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k:f"{v:.10f}" if isinstance(v,(np.floating,float)) else v for k,v in r.items()})
    return out.getvalue().encode("ascii")
def stream(seed):return np.random.Generator(np.random.PCG64(seed))
def rho(v,w):
    a=rankdata(v,axis=-1,method="average")
    b=rankdata(w,axis=-1,method="average")
    a-=a.mean(-1,keepdims=True);b-=b.mean(-1,keepdims=True)
    with np.errstate(divide="ignore",invalid="ignore"):
        return (a*b).sum(-1)/np.sqrt((a*a).sum(-1)*(b*b).sum(-1))
def bands(v):
    v=np.asarray(v); v=v[np.isfinite(v)]
    low,mid,high=np.quantile(v,[.025,.5,.975],method="linear")
    return dict(valid=len(v),p025=low,p50=mid,p975=high)
def describe(v):
    lo,q1,mid,q3,hi=np.quantile(v,[0,.25,.5,.75,1],method="linear")
    return dict(n=len(v),minimum=lo,q1=q1,median=mid,q3=q3,maximum=hi)
def stable_median(v,idx):
    assert np.isfinite(v).all()
    a,b=np.quantile(np.median(v[idx],axis=1),[.025,.975],method="linear")
    return dict(median=np.median(v),boot_low=a,boot_high=b)
def loo(v):
    return np.array([np.median(np.delete(v,i)) for i in range(len(v))])
def qboot(v,idx):
    ret=describe(v);out=stable_median(v,idx);leave=loo(v)
    return {**ret,**out,"loo_low":leave.min(),"loo_high":leave.max()}

def calculate(folder):
    ss=read(folder/"results/slides.csv")
    fs=read(folder/"results/fields.csv")
    assert len(ss)==20 and len(fs)==960
    code=[r['code'] for r in ss]
    assert code==[f"S{i:02}" for i in range(1,21)]
    assert [(r['code'],int(r['field'])) for r in fs]==[(c,k) for c in code for k in range(1,49)]
    def field(k):return np.asarray([float(z[k]) for z in fs]).reshape(20,48)
    def slide(k):return np.asarray([float(z[k]) for z in ss])
    mx,my,side=map(slide,('mpp_x','mpp_y','side_px'))
    area=mx*my*(side/4)**2/1e6
    assert np.allclose(area[:,None],field('area_mm2'),rtol=0,atol=1e-13)
    density=field('inflammatory').astype('int64')
    pix=field('unet_positive_pixels').astype('int64')
    assert np.array_equal(density,field('inflammatory')) and np.array_equal(pix,field('unet_positive_pixels'))
    assert np.all((density>=0)&(density<=field('nuclei'))) and np.all((pix>=0)&(pix<=4096))
    arr={'inflammatory_per_mm2':density,'unet_area_pct':pix}
    scale={'inflammatory_per_mm2':1/area,'unet_area_pct':np.full(len(ss),100/4096)}
    full={k:v.sum(axis=1)/48*scale[k] for k,v in arr.items()}
    assert np.allclose(full['inflammatory_per_mm2'],slide('field_inflammatory_mm2'))
    assert np.allclose(full['unet_area_pct'],slide('unet_area_pct'))
    passing=slide('accepted')
    assert (passing==48).all() and np.all(slide('examined')>=passing)
    qual=np.minimum(field('coverage'),field('core_coverage'))
    assert np.all(qual>=.70) and np.all(qual<=1)
    yield_pct=100*passing/slide("examined")
    group=side<512
    assert np.array_equal(group,[r['hover_upsampled']=='True' for r in ss])
    idx=stream(26122631).integers(0,20,size=(B,20))
    pool={**full,'screen_yield_pct':yield_pct,'examined':slide('examined'),
          'zero_inflammatory_pct':(density==0).mean(1)*100}
    out={}
    out["slide_summaries"]=[dict(metric=k,**qboot(v,idx)) for k,v in pool.items()]
    out["screen_totals"]=[dict(
        slides=len(ss),fields=len(fs),examined=int(slide('examined').sum()),
        pooled_screen_yield_pct=100*len(fs)/slide("examined").sum(),
        zero_inflammatory_fields=int((density==0).sum()),
        zero_unet_fields=int((pix==0).sum()),zero_nucleus_fields=int((field('nuclei')==0).sum()))]
    selected=[]
    for threshold in [.7,.8,.9]:
        keep=qual>=threshold
        counts=keep.sum(axis=1)
        ok=counts>0
        draws=idx if ok.all() else stream(26122631).integers(0,ok.sum(),size=(B,ok.sum()))
        for k,v in arr.items():
            updated=(v*keep).sum(axis=1)[ok]/counts[ok]*scale[k][ok]
            diff=updated-full[k][ok]
            delta=stable_median(diff,draws)
            selected.append(dict(threshold=threshold,metric=k,n_fields=counts.sum(),n_slides=ok.sum(),
                n_at_least_24=(counts>=24).sum(),min_fields=counts.min(),med_fields=np.median(counts),
                max_fields=counts.max(),**stable_median(updated,draws),median_paired_change=delta['median'],
                change_low=delta['boot_low'],change_high=delta['boot_high']))
    out['thresholds']=selected
    rng=stream(26122632);work={k:[] for k in [*arr,"nominal_inflammatory_per_mm2"]}
    for start in range(0,B,100):
        # Uniform random ordering independently for every slide and iteration.
        ix=rng.random((100,20,48)).argsort(axis=-1)[:,:,:24]
        for k,x in work.items():
            kind=k if k in arr else 'inflammatory_per_mm2'
            v=arr[kind]
            f=scale[kind] if k in arr else np.broadcast_to(1/.001024,20)
            first=np.take_along_axis(v[None,:,:],ix,axis=2).sum(axis=2)
            second=v.sum(axis=1)-first
            a,b=first/24*f,second/24*f
            correlation=rho(a,b)
            if not start:assert np.isclose(correlation[0],spearmanr(a[0],b[0]).statistic)
            x.append(np.stack([correlation,np.median(np.abs(a-b),axis=1)]))
    split=[]
    for k,pieces in work.items():
        vals=np.concatenate(pieces,axis=1)
        for i,measure in enumerate(['spearman_between_halves','median_abs_half_difference']):
            split.append(dict(metric=k,quantity=measure,draws=B,**bands(vals[i])))
    out['split_halves']=split
    rng=stream(26122633)
    values={k:[] for k in arr}
    for start in range(0,B,100):
        ix=rng.integers(0,48,size=(100,20,48))
        for k,v in arr.items():
            y=np.take_along_axis(v[None,:,:],ix,axis=2).sum(axis=2)/48*scale[k]
            values[k].append(y)
    widths=[]
    for k,samples in values.items():
        lo,hi=np.quantile(np.concatenate(samples),[.025,.975],axis=0,method='linear')
        widths.append(dict(metric=k,**describe(hi-lo)))
    out['field_resample_widths']=widths
    rng=stream(26122634)
    strata=[]
    batches=[]
    for g in [group,~group]:
        batches.append(rng.integers(0,g.sum(),size=(B,g.sum())))
        assert (mx[g]==my[g]).all() and len(np.unique(mx[g]))==len(np.unique(side[g]))==1
        strata.append(dict(group='upsampled' if np.array_equal(group,g) else 'downsampled',n=g.sum(),
                          native_mpp=mx[g][0],input_width_px=int(side[g][0]/2),target_width_px=256,
                          effective_mpp=mx[g][0]*side[g][0]/512,core_area_mm2=area[g][0]))
    out['calibration']=strata
    factors=[]
    for k in ['inflammatory_per_mm2','unet_area_pct','screen_yield_pct']:
        a,b=pool[k][group],pool[k][~group]
        diff=np.median(a[batches[0]],axis=1)-np.median(b[batches[1]],axis=1)
        low,high=np.quantile(diff,[.025,.975],method='linear')
        factors.append(dict(metric=k,n_up=len(a),n_down=len(b),median_up=np.median(a),median_down=np.median(b),
                            up_minus_down=np.median(a)-np.median(b),boot_low=low,boot_high=high))
    out['group_differences']=factors
    original=pool['inflammatory_per_mm2']
    nominal=density.mean(axis=1)/.001024
    out['denominator']=[dict(n=20,original_median=np.median(original),nominal_median=np.median(nominal),
        max_rel_change_pct=100*np.abs(area/.001024-1).max(),spearman=spearmanr(original,nominal).statistic)]
    return out

if __name__=='__main__':
    if not __debug__:raise SystemExit("Use Python with assertions enabled.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pilot',type=Path,default=HERE.parents[1]/"pilot20")
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    assert hashlib.sha256((HERE/'PLAN.md').read_bytes()).hexdigest()==(HERE/'PLAN.sha256').read_text().strip()
    if args.out:args.out.mkdir(parents=True,exist_ok=True)
    for n,rows in calculate(args.pilot).items():
        data=encode(rows)
        if args.out:(args.out/(n+'.csv')).write_bytes(data)
        else:assert (HERE/'results'/(n+'.csv')).read_bytes()==data,n
        print(n,len(rows),'rows',('saved' if args.out else 'verified'))
