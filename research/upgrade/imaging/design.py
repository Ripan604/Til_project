"""Locked planning simulation and sampling frame only. Never distribute cache/."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from manifest import base,root,digest
import numpy as np,pandas as pd,json
from scipy.stats import t
out=base/'results'
out.mkdir(exist_ok=True)
cache=base/'cache';cache.mkdir(exist_ok=True)
def wilson(p,n):
    z=1.95996398454
    m=(p+z*z/(2*n))/(1+z*z/n)
    h=z*np.sqrt((p*(1-p)+z*z/(4*n))/n)/(1+z*z/n)
    return m-h,m+h
def plan(rng):
    stats=[];chosen=[]
    for n in (50,80,100,120,150):
        ok=True
        for sd in [.15,.25,.35]:
            for mu in [0.,-.15,.15,-.20,.20]:
                k=rng.binomial(n,.90,10000)
                x=mu+sd*rng.normal(size=10000)/np.sqrt(k)
                width=t.ppf(.975,k-1)*sd*np.sqrt(rng.chisquare(k-1)/((k-1)*k))
                a,b=x-width,x+width
                dc=np.select([a>.1,b<-.1,(a>-.1)&(b<.1)],[1,-1,0],2)
                p=float((dc==np.sign(mu)).mean());lo,hi=wilson(p,len(dc))
                stats.append(dict(planned_n=n,sd=sd,mean=mu,mean_usable=k.mean(),median_half_width=np.median(width),correct=p,low=lo,high=hi,inconclusive=(dc==2).mean()))
                if sd==.25 and mu in [0.,.20,-.20] and p<.80:ok=False
        if ok and n>=80:chosen.append(n)
    df=pd.DataFrame(stats)
    df.to_csv(out/'design_precision.csv',index=False)
    print(df[(df.sd==.25)&(df['mean'].abs()!=.15)].pivot(index='planned_n',columns='mean',values='correct'))
    return min(chosen) if chosen else 150
def cube(x,n,rng):
    N=len(x);p=np.full(N,n/N);order=rng.permutation(N)
    a=np.column_stack((np.ones(N),x)).T
    r=np.linalg.matrix_rank(a)
    while True:
        ids=order[(p[order]>0)&(p[order]<1)]
        if len(ids)<2:break
        i=ids[:r+1]
        v=a[:,i]
        _,s,vh=np.linalg.svd(v,full_matrices=True)
        rank=(s>1e-8).sum()
        if rank==len(i):
            i=ids[:2];u=np.array([1.,-1.])
        else:u=vh[rank]
        u[np.abs(u)<1e-10]=0
        j=u>0;h=u<0
        f=min(((1-p[i[j]])/u[j]).min(),(-p[i[h]]/u[h]).min())
        b=min((p[i[j]]/u[j]).min(),((p[i[h]]-1)/u[h]).min())
        p[i]+=u*(f if rng.random()<b/(b+f) else -b)
        p[p<1e-8]=0;p[p>1-1e-8]=1
    assert np.all(np.isin(p,[0,1])) and int(sum(p))==n
    return p.astype(bool)
def roster(rng,n):
    df=pd.read_csv(root/'paired/cache/manual_paired.csv',usecols=['patient_id','stage','TIL_pct']).sort_values('patient_id')
    df['site']=df.patient_id.str[5:7]
    d=pd.read_excel(root/'prognosis/cache/til.xlsx',usecols=['Slide','ParticipantBarcode']).rename(columns={'ParticipantBarcode':'patient_id'})
    d=d[d.patient_id.isin(df.patient_id)].copy()
    d['slide']=d.Slide.str[:23]
    f=pd.DataFrame(json.loads((root/'extension/slides/cache/files.json').read_bytes())['data']['hits'])
    f['slide']=f.file_name.str.split('.').str[0]
    f=f[f.slide.isin(d.slide)&f.access.eq('open')]
    df=df.merge(d[['slide','patient_id']],how='left',validate='1:1').merge(f[['file_size','slide','id']],how='left',validate='1:1')
    assert len(df)==df.patient_id.nunique()==392
    for j,k,m in [('size_Q','file_size',4),('score_T','TIL_pct',3)]:
        df[j]=pd.qcut(df[k],m,labels=list(map(str,range(1,m+1)))).astype('string')
    strata=['stage','site','size_Q','score_T']
    df[strata]=df[strata].fillna('unknown')
    x=pd.get_dummies(df[strata],prefix_sep=':',dtype=float)
    method='cube'
    try:sel=cube(x.values,n,rng)
    except (np.linalg.LinAlgError,AssertionError,ValueError):
        method='SRS';sel=np.zeros(len(df),bool);sel[rng.choice(len(df),size=n,replace=False)]=True
    df['selection_probability']=n/len(df);df['selected']=sel
    path=cache/'roster.csv';df.to_csv(path,index=False)
    s=x.loc[sel].mean();u=x.loc[~sel].mean();smd=(s-u)/np.sqrt((s*(1-s)+u*(1-u))/2)
    tab=pd.DataFrame(dict(selected_n=x.loc[sel].sum().astype(int),unselected_n=x.loc[~sel].sum().astype(int),selected_rate=s,unselected_rate=u,SMD=smd))
    tab.index.name='margin';tab.to_csv(out/'design_balance.csv')
    report=dict(design=method,frame_n=len(df),selected_n=int(sel.sum()),missing_size=int(df.file_size.isna().sum()),inclusion_probability=n/len(df),roster_sha256=digest(path),selected_bytes=int(df.file_size[sel].sum()),largest_selected_slide_bytes=int(df.file_size[sel].max()),max_abs_SMD=float(smd.abs().max()),over_0_1=int((smd.abs()>.1).sum()),number_of_margins=len(smd),acquired_bytes=0)
    (out/'design.json').write_text(json.dumps(report,indent=2))
    print(report)
if __name__=='__main__':
    a,b,_=map(np.random.default_rng,np.random.SeedSequence(25122608).spawn(3))
    roster(b,plan(a))

