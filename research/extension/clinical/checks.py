"""Exploratory analyses 5 to 7. Run with the locked survival environment."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, chi2
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import proportional_hazard_test
from hashlib import sha256
import warnings

out=Path(__file__).resolve().parent
root=out.parents[1]
d=pd.read_csv(root/'paired/cache/manual_paired.csv').sort_values('patient_id')
assert d.patient_id.nunique()==len(d)==392
rng=np.random.default_rng(392314)
B=10000
rows=[]
def add(name,cohort,n,point,samples):
    assert len(samples)==B and np.isfinite(samples).all()
    l,h=np.percentile(samples,[2.5,97.5])
    rows.append(dict(measure=name,cohort=cohort,n=n,estimate=point,lower=l,upper=h))
def diff(m):
    r=rankdata(m,axis=1);r-=r.mean(axis=1,keepdims=True)
    r/=np.sqrt((r*r).sum(axis=1,keepdims=True))
    return np.sum(r[:,:,0]*(r[:,:,2]-r[:,:,1]),axis=1)
z={}
for name,sub in [('MSI_high',d[d.MSI.isin(['MSI-H','MSI-H/POLE'])]),('MSS',d[d.MSI.eq('MSS')])]:
    x=sub[['TIL_pct','TIL_grade','stromal_grade']].to_numpy(float)
    n=len(x)
    b=np.concatenate([diff(x[rng.integers(0,n,(200,n))]) for _ in range(B//200)])
    z[name]=(diff(x[None])[0],b)
    add('delta_rho',name,n,*z[name])
add('difference','MSI_high_minus_MSS',d.MSI.isin(['MSI-H','MSI-H/POLE','MSS']).sum(),z['MSI_high'][0]-z['MSS'][0],z['MSI_high'][1]-z['MSS'][1])
# Reconstruct Zhang counts from the independently verified raw map-derived data.
a=pd.read_excel(root/'replication/cache/tcga_metadata.xlsx').rename(columns={'caseid':'patient_id'})
u=pd.read_csv(root/'replication/cache/overlap.csv')
b=u[['patient_id','regional','restricted']].merge(a[['patient_id','tissue','tumor','lymph','til']],validate='1:1')
assert len(b)==324 and np.allclose(b.regional,100*b.lymph/b.tissue) and np.allclose(b.restricted,100*b.til/b.tumor)
assert (b.tissue>b.tumor).all() and (b.lymph>=b.til).all() and (b.tumor>=b.til).all()
b['non_tumour_tissue']=b.tissue-b.tumor
b['non_tumour_positive']=b.lymph-b.til
assert (b.non_tumour_positive<=b.non_tumour_tissue).all()
counts=b[['tissue','tumor','lymph','til','non_tumour_tissue','non_tumour_positive']].sum().astype(int)
counts['zero_positive']=int(sum(b.lymph==0))
counts.to_csv(out/'patch_counts.csv',header=['count'])
q=b[b.lymph>0]
idx=rng.integers(0,len(q),size=(B,len(q)))
def ratio(a,b):
    return 100*a/b
for label,num,den in [('positive_inside','til','lymph'),('positive_outside','non_tumour_positive','lymph'),('area_inside','tumor','tissue'),('area_outside','non_tumour_tissue','tissue'),('rate_inside','til','tumor'),('rate_outside','non_tumour_positive','non_tumour_tissue')]:
    x,y=q[num].to_numpy(float),q[den].to_numpy(float)
    value=ratio(x,y)
    add(label,'patient_mean_pct',len(q),value.mean(),value[idx].mean(1))
    add(label,'patch_pooled_pct',len(q),ratio(x.sum(),y.sum()),ratio(x[idx].sum(1),y[idx].sum(1)))
    add(label,'patient_median_pct',len(q),np.median(value),np.median(value[idx],axis=1))
for label,v in [('outside_share_minus_area',ratio(q.non_tumour_positive,q.lymph)-ratio(q.non_tumour_tissue,q.tissue)),('outside_minus_inside_rate',ratio(q.non_tumour_positive,q.non_tumour_tissue)-ratio(q.til,q.tumor))]:
    add(label,'patient_mean_pp',len(q),v.mean(),v.to_numpy()[idx].mean(1))
pd.DataFrame(rows).to_csv(out/'contrasts.csv',index=False)
print(counts.to_dict());print(pd.DataFrame(rows).round(5).to_string(index=False))
# TCGA-CDR progression-free interval, distinct from OS, DFS and DFI.
e=d.dropna(subset=['PFI','PFI_days'])
t=e[e.PFI_days>0]
p=t.dropna(subset=['age','sex','stage','TIL_pct','TIL_grade','stromal_grade']).copy()
assert p.PFI.isin([0,1]).all() and p.stage.isin(['I','II','III','IV']).all()
p['age10']=(p.age-65)/10;p['male']=p.sex.map({'MALE':1,'FEMALE':0})
for name in ['II','III','IV']: p['stage_'+name]=p.stage.eq(name).astype(int)
p['AI10']=p.TIL_pct/10
core=['age10','male','stage_II','stage_III','stage_IV','TIL_grade','stromal_grade']
results=[];ll=[]
for model,extra in [('grades',[]),('grades_and_AI',['AI10'])]:
    frame=p[['PFI_days','PFI']+core+extra].reset_index(drop=True)
    f=CoxPHFitter().fit(frame,'PFI_days','PFI')
    ph=proportional_hazard_test(f,frame,time_transform='rank').summary
    for term,g in f.summary.iterrows():
        results.append(dict(model=model,n=len(p),events=int(p.PFI.sum()),term=term,HR=g['exp(coef)'],lower=g['exp(coef) lower 95%'],upper=g['exp(coef) upper 95%'],p=g.p,PH_rank_p=ph.loc[term,'p']))
    ll.append(f.log_likelihood_)
lr=2*(ll[1]-ll[0])
flow=dict(eligible=len(d),missing_endpoint=len(d)-len(e),nonpositive=len(e)-len(t),incomplete_covariates=len(t)-len(p),n=len(p),events=int(p.PFI.sum()),LR=lr,p=chi2.sf(lr,1))
print(flow)
pd.DataFrame([flow]).to_csv(out/'pfi_flow.csv',index=False)
f=pd.DataFrame(results);f.to_csv(out/'pfi.csv',index=False);print(f.round(5).to_string(index=False))
