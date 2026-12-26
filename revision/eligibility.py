"""Run inside the private research tree. Saves aggregate attrition only."""
from pathlib import Path
import json
import pandas as pd
d=pd.read_csv('paired/cache/manual_paired.csv').set_index('patient_id',verify_integrity=True)
out={}
for name in ('OS','PFI'):
    t=d[name+'_days']
    a=t.notna() & d[name].notna()
    assert (t[a]>=0).all() and d.loc[a,name].isin([0,1]).all()
    kept=d.loc[a & t.gt(0)]
    assert not kept[['age','sex','TIL_pct','TIL_grade','stromal_grade']].isna().any().any()
    x=kept.dropna(subset=['stage'])
    assert set(x.stage)<=set(['I','II','III','IV'])
    out[name]=dict(n=len(d),missing=int((~a).sum()),day0=int((a & t.eq(0)).sum()),
                   day0_events=int(d.loc[a & t.eq(0),name].sum()),
                   missing_stage=len(kept)-len(x),complete=len(x),events=int(x[name].sum()))
    assert out[name]['missing']+out[name]['day0']+out[name]['missing_stage']+len(x)==len(d)
Path(__file__).with_name('eligibility.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
print(out)
