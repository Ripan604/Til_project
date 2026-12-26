"""Run from a private research root. Default is planning only, no new field extraction."""
from maps import *
import ast,inspect,csv
from scipy.stats import t
# Reuse the archived cube sampler without invoking the legacy data writer.
source=Path('upgrade/imaging/design.py').read_text('utf8')
node=next(f for f in ast.parse(source).body if getattr(f,'name',None)=='cube')
exec(compile(ast.Module([node],type_ignores=[]),'design.py','exec'))
def draw(frame,n=50):
    d=frame.sort_values('id').copy()
    for k in ['size','score']:d[k+'_T']=pd.qcut(d[k],3,labels=['low','middle','high'])
    b=pd.get_dummies(d[['site','size_T','score_T']],dtype=float)
    assert d.id.is_unique and len(d)>=n and not d.isna().any().any()
    selected=cube(b.values,n,np.random.default_rng(26122615))
    assert selected.sum()==n
    # Publish anonymous site counts, not site keys or selections.
    res=pd.DataFrame({'frame':b.sum(),'drawn':b[selected].sum(),'others':b[~selected].sum()})
    res['label']=[f'site {i+1}' if k.startswith('site_') else k for i,k in enumerate(res.index)]
    return d[selected],res
def future(frame,reader):
    """For later use with calibrated private roster only. reader(row) must call
    pilot.sample and fixed inference, returning original columns or an exception."""
    assert frame.fit.all() and not frame.used.any()
    sample,balance=draw(frame);results=[];lost=[]
    for _,row in sample.iterrows():
        try:
            x=reader(row)
            assert x.groupby('positive').size().to_dict()=={0:12,1:12}
            assert np.isfinite(x.inflammatory).all()
            u=x.groupby('positive').inflammatory.mean()
            results.append((row.site,u[1]-u[0]))
        except Exception as err:lost.append((row.id,type(err).__name__))
    # Keep the loss log privately.
    df=pd.DataFrame(results,columns=['site','difference'])
    def boot(v):
        if len(v)<2:return [len(v),None,None,None]
        y=np.random.default_rng(26122616).choice(v,size=(10000,len(v))).mean(1)
        return [len(v),np.mean(v),*np.quantile(y,[.025,.975])]
    return lost,balance,{'overall':boot(df.difference),**{k:boot(df[df.site!=k].difference) for k in df.site.unique()}}
def original():
    Y=Path('extension/vision/cache')
    arrays=[]
    for j,row in enumerate(csv.DictReader((C/'pairs.csv').open(encoding='utf-8-sig'))):
        f=Y/(hashlib.sha256(row['slide'].encode()).hexdigest()[:24]+'.npz')
        if not f.exists():continue
        with np.load(f) as a:
            assert len(a['pos'])==24 and a['pos'].sum()==12
            arrays.append(pd.DataFrame(dict(slide=j,pos=a['pos'],inflammatory=a['nuclei'][:,2],STR=(a['prob'].argmax(1)==7)*100)))
    d=pd.concat(arrays);assert len(d)==288
    tab=pd.read_csv('extension/vision/results/field_contrasts.csv').query('analysis=="all"').set_index('variable')
    rng=np.random.default_rng(411289);rows=[]
    for name in tab.index:
        idx=rng.integers(12,size=(10000,12))
        if name not in ['STR','inflammatory']:continue
        x=d.groupby(['slide','pos'])[name].mean().unstack()
        y=(x[1]-x[0]).values;lo,hi=np.percentile(y[idx].mean(1),[2.5,97.5])
        np.testing.assert_allclose([y.mean(),lo,hi],tab.loc[name,['gap','lo','hi']].astype(float),atol=1e-10)
        rows.append(dict(metric=name,negative=x[0].mean(),positive=x[1].mean(),difference=y.mean(),lo=lo,hi=hi,sd=y.std(ddof=1),n=12))
    pd.DataFrame(rows).to_csv(O/'pilot_replay.csv',index=False)
    sd=next(r['sd'] for r in rows if r['metric']=='inflammatory')
    return {n:t.ppf(.975,n-1)*sd/np.sqrt(n) for n in [40,45,50,60]}
if __name__=='__main__':
    widths=original();print('planning half-widths',widths,flush=True)
    m,d,a,z,dims,frame=preflight()
    exposure={p.stem for p in C.glob('*.svs')}|{p['file_name'][:23] for p in json.loads(Path('pilot20/cache/local_only.json').read_bytes())}
    assert set(frame.loc[frame.used,'key'])==set(frame.key)&exposure
    f=frame[~frame.used].copy();s,b=draw(f)
    assert s.id.equals(draw(f)[0].id)
    b.to_csv(O/'balance.csv',index=False)
    rec=dict(candidates=len(d),previously_screened=int(frame.used.sum()),calibrated_verified=int(frame.fit.sum()),unexposed_calibrated=int(f.fit.sum()),provisional=len(f),design_n=len(s),inclusion_probability=len(s)/len(f),bytes=int(s['size'].sum()),max_file=int(s['size'].max()),frame_bytes=int(f['size'].sum()),halfwidths=widths)
    (O/'planning.json').write_text(json.dumps(rec,indent=2))
    print(rec)
