"""Post-review descriptive checks specified in REVIEW_CHECKS.md, 25 Dec 2026.
Only writes grouped summaries. Input grades remain exactly as released.
"""
from sources import clinical, read, OUT
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from math import comb

def distributions(d):
    rows=[]
    for name,keep in [('MSI-H',d.MSI.isin(['MSI-H','MSI-H/POLE'])),('MSS',d.MSI.eq('MSS'))]:
        g=d.loc[keep]
        n=len(g)
        assert n=={'MSI-H':61,'MSS':302}[name]
        q=np.percentile(g.TIL_pct,[25,50,75])
        row=dict(group=name,n=n,q1=q[0],median=q[1],q3=q[2])
        for label,col in [('stromal','stromal_grade'),('epithelial','TIL_grade')]:
            a=g[col].to_numpy()
            assert np.isin(a,range(4)).all()
            count=[int((a==k).sum()) for k in range(4)]
            pairs=sum(comb(x,2) for x in count)
            assert pairs==np.triu(a[:,None]==a[None,:],k=1).sum()
            row.update({label+'_'+str(i):v for i,v in enumerate(count)})
            row[label+'_tied_pairs']=pairs
            row[label+'_ties_percent']=100*pairs/comb(n,2)
        rows.append(row)
    frame=pd.DataFrame(rows)
    frame.to_csv(OUT/'msi_margins.csv',index=False)
    print(frame.to_string(index=False))

def comparison(d):
    s=read('Wu');s.index=s.key
    df=d.join(s.value,how='inner',validate='one_to_one')
    cats=['desert','excluded','inflamed']
    data=[df.loc[df.value==c,['stromal_grade','TIL_grade']].to_numpy() for c in cats]
    assert [len(v) for v in data]==[79,61,49]
    # Compute the rank probability via counts in each grade, preserving pairs.
    def prob(a,b):
        counts=lambda x:np.stack([(x==k).sum(axis=1) for k in range(4)],axis=-1)
        x,y=counts(a),counts(b)
        return (x*(np.cumsum(y,axis=-1)-.5*y)).sum(-1)/(a.shape[1]*b.shape[1])
    rng=np.random.default_rng(25122601)
    v=[prob(data[2][None],data[1][None])]
    for _ in range(100):
        # Consume the original desert draw as well, matching the released analysis.
        _,e,i=[a[rng.integers(0,len(a),(100,len(a)))] for a in data]
        v.append(prob(i,e))
    p=np.vstack(v)
    source=pd.read_csv(OUT/'phenotype_pairs.csv').iloc[1:3]
    assert np.allclose(p[0],source.estimate,rtol=0,atol=1e-13)
    assert np.allclose(np.percentile(p[1:],[2.5,97.5],axis=0).T,source[['lo','hi']],rtol=0,atol=1e-13)
    for j in range(2):
        assert abs(mannwhitneyu(data[2][:,j],data[1][:,j]).statistic/(49*61)-p[0,j])<1e-13
    diff=p[:,0]-p[:,1];lo,hi=np.percentile(diff[1:],[2.5,97.5])
    frame=pd.DataFrame([dict(inflamed=49,excluded=61,replicates=len(p)-1,stromal=p[0,0],
                      epithelial=p[0,1],difference=diff[0],lower=lo,upper=hi)])
    frame.to_csv(OUT/'phenotype_grade_difference.csv',index=False)
    print(frame.to_string(index=False))
if __name__=='__main__':
    d=clinical()
    distributions(d)
    comparison(d)
