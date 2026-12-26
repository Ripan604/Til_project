"""Reconstruct paired changes in Spearman contrasts. Source rows remain local."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib
from scipy.stats import rankdata
P=Path(__file__).resolve().parent
B=P.parent
def resample(x):
    # Midrank recoding only within the sensitivity function. No original category overwritten.
    rng=np.random.default_rng(22886)
    draws=[]
    for a in range(101):
        u=x[None] if not a else x[rng.integers(0,len(x),(100,len(x)))]
        vals=[]
        for j in [-1,0,1,2]:
            y=u.copy()
            if j>=0:y[:,:,1:]-=(u[:,:,1:]>j).astype(float)
            z=rankdata(y,axis=1)
            z-=z.mean(axis=1,keepdims=True)
            z/=np.linalg.norm(z,axis=1,keepdims=True)
            vals.append((z[:,:,0:1]*z[:,:,1:]).sum(1))
        draws.append(np.stack(vals,axis=1))
    return np.concatenate(draws)
def stats(col):return [col[0],*np.quantile(col[1:],[.025,.975])]
def run():
    f=B/'paired/cache/grasso.xlsx'
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='940a2fe4fabec65aaee1fe665c448c9ee120afe2656e6864034ce165500f65ec'
    z=pd.read_csv(B/'paired/cache/manual_paired.csv').sort_values('patient_id').set_index('patient_id',verify_integrity=True)
    h=pd.read_csv(B/'grading/results/recoding.csv')
    book=pd.ExcelFile(f)
    s1=book.parse(0,header=2).set_index('Sample',verify_integrity=True)
    s23=book.parse('Table S23- Excluded samples',header=2).set_index('Sample',verify_integrity=True)
    outside=s23.loc[z.index.intersection(s23.index)]
    assert len(outside)==17 and len(z)==392
    rows=[]
    for k,d in [('paired',z),('paired_in_S1',z[z.index.isin(s1.index)])]:
        x=d[['TIL_pct','TIL_grade','stromal_grade']].to_numpy(float)
        b=resample(x)
        gap=b[:,:,1]-b[:,:,0]
        for j,name in enumerate(['four_codes','merge_01','merge_12','merge_23']):
            y=h[(h['sample']==k)&(h.scheme==name)].set_index('term')
            for term,arr in [('st_minus_ep',gap[:,j]),('ep',b[:,j,0]),('st',b[:,j,1])]:
                np.testing.assert_allclose(stats(arr),y.loc[term,['estimate','low','high']].to_numpy(float),rtol=0,atol=2e-12)
            rows.append([k,name,len(d),*stats(gap[:,j]),*stats(gap[:,j]-gap[:,0])])
    return pd.DataFrame(rows,columns='sample scheme n gap lo hi change change_lo change_hi'.split()),outside.Reason.value_counts().rename_axis('source_reason').reset_index(name='cases')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    for name,obj in zip(['grade_changes','source_exclusions'],run()):
        path=P/'results'/(name+'.csv')
        if '--write' in sys.argv:obj.to_csv(path,index=False)
        pd.testing.assert_frame_equal(obj,pd.read_csv(path),check_exact=False,rtol=0,atol=2e-12)
        print(obj.to_string(index=False))

