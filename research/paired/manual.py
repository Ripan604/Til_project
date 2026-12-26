"""Conventional histopathology from Grasso et al., Cancer Discovery 2018.
CC BY 4.0 supplemental tables S12 and S1, https://doi.org/10.1158/2159-8290.22532702.v1.
Derived measures recoded by this script. The AI score comes from the separate prognosis analysis.
Do not infer exact slide identity from the patient key.
"""
from pathlib import Path
import argparse, json, hashlib, warnings
import numpy as np
import requests, pandas as pd
from scipy.stats import rankdata, pearsonr, spearmanr
HERE = Path(__file__).resolve().parent
CACHE, OUT = HERE / "cache", HERE / "results"
for folder in [CACHE, OUT]:
    folder.mkdir(exist_ok=True)

SEED, B, P = 20261224, 10000, 49999

def describe(y):
    stats=y.describe().to_dict()
    stats.update(zeros=int(y.eq(0).sum()), distinct=int(y.nunique()))
    return stats

def norm(v):
    d = v - v.mean(axis=-1,keepdims=True)
    return d / np.linalg.norm(d,axis=-1,keepdims=True)

def stats(x,y,seed):
    """Patient-level resampling, average tied ranks recalculated in every bootstrap draw."""
    rng = np.random.default_rng(seed)
    r = spearmanr(x,y).statistic
    pear = pearsonr(x,y).statistic
    rx,ry = norm(rankdata(x)),norm(rankdata(y))
    assert np.isclose(r,(rx*ry).sum())
    boot, bootp = [],[]
    for start in range(0,B,250):
        idx = rng.integers(0,len(y),size=(min(B-start,250),len(y)))
        a,b = x[idx],y[idx]
        boot.extend((norm(rankdata(a,axis=1)) * norm(rankdata(b,axis=1))).sum(axis=1))
        bootp.extend((norm(a) * norm(b)).sum(axis=1))
    lo,hi = np.quantile(boot,[0.025,0.975])
    plo,phi = np.quantile(bootp,[0.025,0.975])
    ge = 0
    for start in range(0,P,500):
        shuf=rng.permuted(np.broadcast_to(ry,(min(P-start,500),len(y))),axis=1)
        ge += int((np.abs((shuf*rx).sum(axis=1)) >= abs(r)-1e-12).sum())
    return dict(n=len(x),rho=r,rho_lo=lo,rho_hi=hi,p_perm=(ge+1)/(P+1),pearson=pear,pearson_lo=plo,pearson_hi=phi)



URL="https://ndownloader.figshare.com/files/39995939"
SHA="940a2fe4fabec65aaee1fe665c448c9ee120afe2656e6864034ce165500f65ec"

def fetch_manual():
    book=CACHE/"grasso.xlsx"
    if not book.exists():
        r=requests.get(URL,timeout=180)
        r.raise_for_status()
        book.write_bytes(r.content)
    assert hashlib.sha256(book.read_bytes()).hexdigest()==SHA
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",category=UserWarning,module="openpyxl")
        x=pd.ExcelFile(book)
        s12=x.parse("Table S12- Path. assessment",header=5,usecols="B,E:G")
        s1=x.parse(0,header=2,usecols=["Sample","MsiStatus"])
    assert "TIL" in s12.columns[2] and "stroma" in s12.columns[3]
    s12.columns=["patient_id","differentiation","TIL_grade","stromal_grade"]
    s1.columns=["patient_id","MSI"]
    assert s12.patient_id.str.fullmatch("TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}").all()
    assert s12.TIL_grade.isna().equals(s12.stromal_grade.isna())
    df=s12.dropna(subset=["TIL_grade","stromal_grade"]).merge(s1,on="patient_id",how="left",validate="one_to_one")
    assert df[["TIL_grade","stromal_grade"]].isin([0,1,2,3]).all().all()
    df[["TIL_grade","stromal_grade"]]=df[["TIL_grade","stromal_grade"]].astype(int)
    df.to_csv(CACHE/"manual.csv",index=False)
    print(len(s12),"S12 rows,",len(df),"with comparable grades")
    return df

def paired_delta(x,y,z,seed,B=10000):
    """Difference of two dependent rank correlations, preserving all three measures."""
    from scipy.stats import rankdata
    rng = np.random.default_rng(seed)
    def delta(a,b,c):
        rx,ry,rz = [norm(rankdata(v,axis=-1)) for v in [a,b,c]]
        return np.sum(rx*(rz-ry),axis=-1)
    diffs=[]
    for _ in range(B//250):
        ids=rng.integers(0,len(x),size=(250,len(x)))
        diffs.extend(delta(x[ids],y[ids],z[ids]))
    lo,hi=np.quantile(diffs,[0.025,0.975])
    return dict(delta=delta(x,y,z),lo=lo,hi=hi)

def grade_auc(x,y,seed,B=10000):
    """Exploratory ordinal split (grade 2+ vs 0/1) and stratified resampling."""
    from scipy.stats import rankdata
    rng=np.random.default_rng(seed)
    pos,neg=x[y>=2],x[y<2]
    n,m=len(pos),len(neg)
    def auc(a,b):
        ranks=rankdata(np.concatenate([a,b],axis=-1),axis=-1)
        return (ranks[...,:n].sum(axis=-1)-n*(n+1)/2)/(n*m)
    draws=[]
    for _ in range(B//250):
        draws.extend(auc(rng.choice(pos,size=(250,n)),rng.choice(neg,size=(250,m))))
    lo,hi=np.quantile(draws,[0.025,0.975])
    return dict(pos=n,neg=m,auc=auc(pos,neg),lo=lo,hi=hi)

def partial_ranks(x,y,z,seed,B=10000):
    """Residual correlations adjusted for the other ordinal score as a linear midrank.
    No causal or conditional-independence interpretation is assumed.
    """
    from scipy.stats import rankdata
    def measures(a,b,c):
        rx,ry,rz = [norm(rankdata(v,axis=-1,method="average")) for v in (a,b,c)]
        def partial(first,second,covar):
            def resid(t):
                return norm(t - np.sum(t*covar,axis=-1,keepdims=True)*covar)
            return np.sum(resid(first)*resid(second),axis=-1)
        return np.stack([partial(rx,ry,rz),partial(rx,rz,ry),np.sum(ry*rz,axis=-1)],axis=-1)
    rng = np.random.default_rng(seed)
    draws=[]
    for start in range(0,B,250):
        ids = rng.integers(0,len(x),size=(min(B-start,250),len(x)))
        draws.append(measures(x[ids],y[ids],z[ids]))
    lo,hi=np.quantile(np.concatenate(draws),[0.025,0.975],axis=0)
    est=measures(x,y,z)
    result={k:dict(rho=a,lo=b,hi=c) for k,a,b,c in zip(
        ["epithelial_given_stromal","stromal_given_epithelial","between_grades"],est,lo,hi)}
    # With no AI ties, perfectly sorting the continuous scores by grade achieves
    # the maximal Spearman correlation constrained by the observed grade counts.
    assert len(x)==len(np.unique(x))
    for label,g in [("epithelial",y),("stromal",z)]:
        tie_counts=np.unique(g,return_counts=True)[1]
        rmax=np.corrcoef(np.arange(1,len(x)+1),rankdata(np.sort(g)))[0,1]
        theoretical=np.sqrt(1-np.sum(tie_counts**3-tie_counts)/(len(x)**3-len(x)))
        assert np.isclose(rmax,theoretical)
        result[label+"_ceiling"]=rmax
    return result


def compare_manual(m,linked_file):
    ai=pd.read_csv(linked_file).dropna(subset=["TIL_pct"])
    assert ai.patient_id.is_unique and ai.TIL_pct.between(0,100).all()
    d=ai.merge(m,on="patient_id",how="inner",validate="one_to_one").sort_values("patient_id")
    d.to_csv(CACHE/"manual_paired.csv",index=False)
    u=ai.loc[~ai.patient_id.isin(d.patient_id)]
    totals=dict(n_ai=len(ai),n_grades=len(m),paired_n=len(d),paired_ai=describe(d.TIL_pct), nonpaired_ai=describe(u.TIL_pct))
    for name,g in [("paired",d),("nonpaired",u)]:
        for c in ["age","stage","sex","site","OS","PFI","MSI","differentiation","TIL_grade","stromal_grade"]:
            if c in g:
                totals[name+"_"+c]=describe(g[c]) if c=="age" else g[c].fillna("Unknown").value_counts().to_dict()
    pd.crosstab(d.TIL_grade,d.stromal_grade).to_csv(OUT/"grade_counts.csv")
    x,y,z=[d[c].to_numpy(float) for c in ["TIL_pct","TIL_grade","stromal_grade"]]
    totals["partial_ranks"]=partial_ranks(x,y,z,SEED+53)
    totals["stromal_minus_epithelial_rho"]=paired_delta(x,y,z,SEED+50)
    totals["epithelial_auc"]=grade_auc(x,y,SEED+51)
    totals["stromal_auc"]=grade_auc(x,z,SEED+52)
    (OUT/"manual_summary.json").write_text(json.dumps(totals,indent=2))
    print(totals)
    df=pd.concat([d.groupby(c).TIL_pct.describe().rename_axis("grade").assign(measure=c)
                  for c in ("TIL_grade","stromal_grade")])
    df.to_csv(OUT/"grade_distributions.csv")
    print(df)
    d["three_levels"]=np.maximum(d.TIL_grade,1)
    cases=[("epithelial","TIL_grade",d),("stromal","stromal_grade",d),("merged_0_1","three_levels",d)]
    for site in sorted(d.site.unique()):
        cases.append((site,"TIL_grade",d.loc[d.site.eq(site)]))
    cases.append(("MSS","TIL_grade",d.loc[d.MSI.eq("MSS")]))
    cases.append(("MSI-H including dual","TIL_grade",d.loc[d.MSI.isin(["MSI-H","MSI-H/POLE"])]))
    results=[]
    for i,(label,key,group) in enumerate(cases):
        if len(group) == len(d) and label in d.site.unique():
            continue
        st=stats(group.TIL_pct.to_numpy(float),group[key].to_numpy(float),SEED+i)
        results.append({"rule":label,**st})
    table=pd.DataFrame(results)
    print(table.to_string(index=False))
    table.to_csv(OUT/"manual_correlations.csv",index=False)

if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--fetch-only",action="store_true")
    ap.add_argument("--ai",type=Path,default=HERE.parent/"prognosis"/"cache"/"linked.csv")
    args=ap.parse_args()
    m=fetch_manual()
    if not args.fetch_only:
        compare_manual(m,args.ai)
