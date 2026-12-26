"""Post hoc check of the PFI association after detecting non-proportional stromal grade.
Use the same 730.5-day threshold as the previously fitted overall survival analysis.
"""
import pandas as pd,numpy as np,sys
from pathlib import Path
from scipy.stats import chi2
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'survival_update'))
from stromal import CORE,fit_one
b=pd.read_csv(root/'paired/cache/manual_paired.csv')
d=b[b.PFI_days.gt(0)].dropna(subset=['PFI','stage','age','sex','TIL_pct','TIL_grade','stromal_grade']).copy().reset_index(drop=True)
d['OS']=d.PFI
d['OS_days']=d.PFI_days
d['age10']=(d.age-65)/10
d['male']=d.sex.map({'FEMALE':0,'MALE':1})
for k in ['II','III','IV']:d['stage_'+k]=d.stage.eq(k).astype(int)
d['AI10']=d.TIL_pct/10
d['epithelial']=d.TIL_grade
d['stromal']=d.stromal_grade
coef=[];change=[]
for nm,q in [('base',[]),('AI',['AI10'])]:
    fit_one(d,CORE+['epithelial']+q,dict(model=nm,n=len(d),events=int(d.PFI.sum())),coef,change)
r=pd.DataFrame(coef);s=pd.DataFrame(change)
assert np.isclose(r.query('model=="AI" and form=="constant" and term=="AI10"').HR.iloc[0],pd.read_csv(here/'pfi.csv').query('term=="AI10"').HR.iloc[0])
r.to_csv(here/'pfi_time.csv',index=False)
s.to_csv(here/'pfi_interaction.csv',index=False)
ll=r[r.form.eq('split')].groupby('model').loglik.first()
print(r.query('model=="AI" and form=="split"').round(4).to_string(index=False));print(chi2.sf(2*(ll.AI-ll.base),1))
print(s.round(5).to_string(index=False))
