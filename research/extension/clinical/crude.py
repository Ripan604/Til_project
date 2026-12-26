"""REMARK descriptive reporting only, no model selection. Estimate unadjusted HRs
for the three individual measures on the same complete OS cohort and report all.
"""
import pandas as pd
from pathlib import Path
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
here=Path(__file__).resolve().parent
x=pd.read_csv(here.parents[1]/'paired/cache/manual_paired.csv')
d=x.loc[x.OS_days.gt(0)].dropna(subset=['OS','stage','age','sex','TIL_pct','TIL_grade','stromal_grade']).copy()
assert len(d)==366 and d.OS.sum()==79
d['AI10']=d.TIL_pct/10
results=[]
for term in ['AI10','TIL_grade','stromal_grade']:
    data=d[['OS','OS_days',term]]
    fit=CoxPHFitter().fit(data,duration_col='OS_days',event_col='OS')
    row=fit.summary.loc[term]
    ph=proportional_hazard_test(fit,data,time_transform='rank')
    results.append(dict(term=term,n=len(d),events=d.OS.sum(),HR=row['exp(coef)'],lower=row['exp(coef) lower 95%'],upper=row['exp(coef) upper 95%'],p=row.p,PH_p=ph.summary.loc[term,'p']))
t=pd.DataFrame(results)
t.to_csv(here/'crude.csv',index=False)
print(t.to_string(index=False))