"""Prospective utility only. No discovery data loaded, no network. CSV contract in EXTERNAL_VALIDATION.md."""
import argparse,sys
from pathlib import Path
import numpy as np,pandas as pd
from joint import compute
def independent(d):
    key=['person','section','site','COAD','independent','original_method','same_section','qc','S','E','X']
    if not set(key)<=set(d):raise ValueError('missing column')
    if d.person.isna().any() or d.person.duplicated().any() or d.section.duplicated().any():raise ValueError('one locked section per participant')
    for k in ['COAD','independent','original_method','same_section','qc']:
        if not d[k].isin([0,1]).all():raise ValueError('undocumented eligibility')
    m=d.copy()
    for name in ['COAD','independent','original_method','same_section','qc','complete']:
        valid=m[name]==1 if name!='complete' else m[['S','E','X','site','section']].notna().all(axis=1)
        print('excluded',name,int((~valid).sum()));m=m.loc[valid]
    if not m[['S','E']].isin(range(4)).all().all() or not m.X.between(0,100).all():raise ValueError('scale error')
    if len(m)<20 or min(m[['S','E','X']].nunique())<2:raise ValueError('insufficient or degenerate series')
    x=m.sort_values('person')[['S','E','X']].to_numpy(float)
    v=compute(x,26122617)[:,0,:]
    print('complete',len(x),'sites',m.site.nunique(),'approximate precision target attained by count',len(x)>=846)
    print('estimate and 95% interval by S, E, S minus E')
    print(np.vstack((v[0],np.quantile(v[1:],[.025,.975],axis=0))).T)
    print('gap interval half-width',np.diff(np.quantile(v[1:,-1],[.025,.975]))[0]/2)
    return v[0]
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path);p.add_argument('--self-test',action='store_true');args=p.parse_args()
    if args.self_test:
        print('SYNTHETIC SOFTWARE TEST ONLY')
        z=np.arange(60);d=pd.DataFrame(dict(person=z,section=z,site=z%3,COAD=1,independent=1,original_method=1,same_section=1,qc=1,S=z%4,E=(z//4)%4,X=z%4))
        a=independent(d)
        if not np.isclose(a[0],1.) or a[2]<.9:raise RuntimeError('direction')
        try:independent(pd.concat([d,d.head(1)]))
        except ValueError:print('PASS repeated record rejected')
        else:raise RuntimeError('duplicate missed')
    elif args.input:independent(pd.read_csv(args.input,dtype={'person':str,'section':str,'site':str}))
    else:p.error('--input or --self-test required')
