"""Robustness to tissue definition, score source and referral-site clustering.
Participant-level inputs remain in cache. Calculations use published scores,
not new slide inference. See the analysis supplement for model definitions.
"""
from pathlib import Path
import hashlib,requests
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
here=Path(__file__).resolve().parent
base=here.parent
out=here/'results';cache=here/'cache'
out.mkdir(exist_ok=True);cache.mkdir(exist_ok=True)
rng=np.random.default_rng(891230)
def fetch():
    f=cache/'tcga_metadata.xlsx'
    if not f.is_file():
        r=requests.get('https://zenodo.org/records/21985179/files/tcga_metadata.xlsx?download=1',timeout=90);r.raise_for_status()
        f.write_bytes(r.content)
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='2f57b10d9ddfa57c68f3042d8e1b1cef52a04d77c72e5fb5ff5842e32c3fbfdd'
    m=pd.read_excel(f).rename(columns={'caseid':'patient_id'})
    assert len(m)==446 and m.patient_id.is_unique and (m.tumor>0).all()
    assert ((m.til<=m.tumor)&(m.til<=m.lymph)&(m.lymph<=m.tissue)).all()
    for a,b in [('til','tumor'),('lymph','tissue'),('tumor','tissue')]:
        assert np.max(np.abs(m[a]/m[b]-m[a+'%']))<=.00005001
    m['regional']=100*m.lymph/m.tissue
    m['restricted']=100*m.til/m.tumor
    return m
def corr(a,b):
    x=a-a.mean(-1,keepdims=True);y=b-b.mean(-1,keepdims=True)
    return (x*y).sum(-1)/np.sqrt((x*x).sum(-1)*(y*y).sum(-1))
def summarise(x,keys):
    im=rankdata(x,axis=-1)
    e,s=im[:,0],im[:,1]
    r=corr(e,s)
    o={}
    for i,k in enumerate(keys):
        a=corr(im[:,i+2],e);b=corr(im[:,i+2],s)
        o[k+'_ep']=a;o[k+'_st']=b;o[k+'_difference']=b-a
        o[k+'_ep_partial']=(a-r*b)/np.sqrt((1-r**2)*(1-b*b))
        o[k+'_st_partial']=(b-r*a)/np.sqrt((1-r**2)*(1-a*a))
    if len(keys)>1:
        for k in keys[1:]:
            o[k+'_vs_Saltz']=corr(im[:,keys.index(k)+2],im[:,2])
        for suffix in ['ep','st','difference','ep_partial','st_partial']:
            for a,b in [('restricted','regional'),('restricted','TIL_pct'),('regional','TIL_pct')]:
                o[a+'_minus_'+b+'_'+suffix]=o[a+'_'+suffix]-o[b+'_'+suffix]
    return pd.DataFrame(o)
def intervals(d,keys,n=10000):
    x=d[['TIL_grade','stromal_grade']+keys].values
    orig=summarise(x.T[None,:,:],keys).iloc[0]
    b=[]
    for _ in range(n//200):
        ids=rng.integers(0,len(x),(200,len(x)))
        b.append(summarise(x[ids].transpose(0,2,1),keys))
    z=pd.concat(b);assert not z.isna().any().any()
    return pd.DataFrame(dict(point=orig,lo=z.quantile(.025),hi=z.quantile(.975)))
def clustered(d):
    a=d[['TIL_grade','stromal_grade','TIL_pct']].values
    g=d.patient_id.str[5:7].to_numpy()
    codes=np.unique(g)
    print('source sites',len(codes),'max',max((g==c).sum() for c in codes))
    def r(mat):
        t=rankdata(mat,axis=0)
        p,q=np.corrcoef(t.T)[2,:2]
        return np.array([p,q,q-p])
    lose=np.stack([r(a[g!=k]) for k in codes])
    inds=[np.where(g==k)[0] for k in codes]
    vals=np.stack([r(a[np.concatenate([inds[j] for j in row])]) for row in rng.integers(0,len(codes),(10000,len(codes)))])
    ranked=rankdata(a,axis=0)
    for ids in inds:ranked[ids]-=ranked[ids].mean(0)
    u,v=np.corrcoef(ranked.T)[2,:2]
    pd.DataFrame(dict(point=r(a),cluster_low=np.quantile(vals,.025,0),cluster_high=np.quantile(vals,.975,0),
        omit_min=lose.min(0),omit_max=lose.max(0),adjusted=[u,v,v-u]),index=['ep','st','difference']).to_csv(out/'sites.csv')
if __name__=='__main__':
    z=fetch()
    t=pd.read_csv(base/'prognosis/cache/linked.csv')
    d=pd.read_csv(base/'paired/cache/manual_paired.csv')
    a=t.merge(z,on='patient_id',validate='one_to_one')
    assert (a.age_x==a.age_y).all() and (a.sex==a.gender.str.upper()).all() and (a.OS_x==a.OS_y).all()
    q=d.merge(z[['patient_id','regional','restricted','sTIL']],on='patient_id',validate='one_to_one')
    assert len(q)==324 and q.site.eq('COAD').all()
    q.to_csv(cache/'overlap.csv',index=False)
    stats=intervals(q,['TIL_pct','regional','restricted','sTIL'])
    stats.to_csv(out/'contrasts.csv')
    print(stats.round(4).to_string())
    clustered(d)
    c=pd.read_excel(base/'prognosis/cache/cdr.xlsx')
    k=d.merge(c,left_on='patient_id',right_on='bcr_patient_barcode',validate='one_to_one')
    tt=pd.read_excel(base/'prognosis/cache/til.xlsx')
    tt=t.merge(tt,left_on='patient_id',right_on='ParticipantBarcode',validate='one_to_one')
    assert tt.Slide.str.endswith('DX1').all()
    assert tt.TIL_on_ink_artifact.eq('-').all()
    assert tt.OS_x.eq(tt.OS_y).all() and np.allclose(tt.OS_days.dropna(),tt[tt.OS_days.notna()].OS_time)
    rec=[]
    for desc,h in [('paired',k),('shared',k[k.patient_id.isin(q.patient_id)]),('not_shared',k[~k.patient_id.isin(q.patient_id)])]:
        rec.append(dict(group=desc,n=len(h),year_min=h.initial_pathologic_dx_year.min(),year_max=h.initial_pathologic_dx_year.max(),
          male=h.sex.eq('MALE').sum(),median_age=h.age.median(),median_AI=h.TIL_pct.median(),high_ep=h.TIL_grade.ge(2).sum(),
          high_st=h.stromal_grade.ge(2).sum(),stage4=h.stage.eq('IV').sum(),MSIH=h.MSI.isin(['MSI-H','MSI-H/POLE']).sum()))
    pd.DataFrame(rec).to_csv(out/'selection.csv',index=False)
    k.groupby('stage').agg(n=('stage','size'),median_AI=('TIL_pct','median'),mean_ep=('TIL_grade','mean'),mean_st=('stromal_grade','mean')).to_csv(out/'by_stage.csv')
    print(pd.read_csv(out/'sites.csv'));print(pd.read_csv(out/'selection.csv'))
