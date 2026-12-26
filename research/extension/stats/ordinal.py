"""Equal-association simulation, polyserial and categorical regression checks.

Run from anywhere, optionally passing the path to paired/cache/manual_paired.csv.
The only exported data are aggregates. No records are downloaded or imputed.
"""
from pathlib import Path
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name] = "1"
import sys
import numpy as np
import pandas as pd
from scipy.special import ndtri, ndtr
from scipy.stats import norm, rankdata, spearmanr, chi2
from scipy.optimize import minimize_scalar, brentq
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
OUT = HERE/"results"
NREP = 10000
BOOT, SIM = 840128, 840129

def read(path):
    records = pd.read_csv(path).sort_values("patient_id")
    assert len(records)==392 and records.patient_id.is_unique
    assert records.site.eq("COAD").all()
    x,e,s = records[["TIL_pct","TIL_grade","stromal_grade"]].to_numpy(float).T
    assert np.isfinite([x,e,s]).all() and len(np.unique(x))==392
    assert np.isin([e,s],[0,1,2,3]).all()
    assert np.array_equal(pd.crosstab(e,s).values,[[46,190,17,0],[2,38,57,2],[0,3,28,2],[0,0,4,3]])
    return x,e.astype(int),s.astype(int)

def normal_scores(x):
    return ndtri((rankdata(x,method="average")-.5)/len(x))

def cuts(y):
    return ndtri(np.r_[0.,np.cumsum(np.bincount(y))/len(y)])

def mass(lo,hi):
    # Symmetry avoids subtracting two CDFs near one.
    use_sf = lo>0
    return ndtr(np.where(use_sf,-lo,hi))-ndtr(np.where(use_sf,-hi,lo))

def poly(z,y):
    b = cuts(y)
    l,u = b[y], b[y+1]
    def nll(r):
        sd = np.sqrt(1-r*r)
        p = mass((l-r*z)/sd,(u-r*z)/sd)
        return -np.log(np.maximum(p,1.e-300)).sum()
    ans = minimize_scalar(nll,bounds=(-.995,.995),method="bounded",options={"xatol":2.e-7})
    assert ans.success and abs(ans.x)<.9949 and ans.fun <= nll(0.)+1.e-5
    return ans.x

def rectangles(ce,cs,rho):
    """Integrate a bivariate normal, conditional on the first grade's latent variable."""
    sd = np.sqrt(1-rho*rho)
    def f(x,lo,hi):
        return np.exp(-x*x/2)/np.sqrt(2*np.pi)*(ndtr((hi-rho*x)/sd)-ndtr((lo-rho*x)/sd))
    mat = np.array([[quad(f,a,b,args=(u,v),epsabs=5.e-13,epsrel=1.e-10)[0]
                     for u,v in zip(cs,cs[1:])] for a,b in zip(ce,ce[1:])])
    assert np.min(mat)>=0 and np.isclose(mat.sum(),1.,atol=1.e-9)
    assert np.allclose(mat.sum(0),np.diff(ndtr(cs))) and np.allclose(mat.sum(1),np.diff(ndtr(ce)))
    return mat

def calibrated(e,s,write_table=True):
    ce,cs = cuts(e),cuts(s)
    counts = pd.crosstab(e,s).values
    def midrank(b):
        p = ndtr(b)
        mid = .5*(p[1:]+p[:-1])-.5
        return mid/np.sqrt(np.dot(np.diff(p),mid**2))
    em,sm = midrank(ce),midrank(cs)
    obs = spearmanr(e,s).statistic
    assert np.isclose(em@counts@sm/len(e),obs)
    def mismatch(r): return em@rectangles(ce,cs,r)@sm-obs
    root = brentq(mismatch,-.95,.985,xtol=1.e-10)
    def nll(r):
        return -np.sum(counts*np.log(np.maximum(rectangles(ce,cs,r),1.e-300)))
    opt = minimize_scalar(nll,method="bounded",bounds=(-.95,.985),options={"xatol":1.e-8})
    assert opt.success and abs(mismatch(root))<1.e-8
    exp = len(e)*rectangles(ce,cs,root)
    if write_table:
        pd.DataFrame([dict(ep=i,st=j,observed=counts[i,j],expected=exp[i,j])
                      for i in range(4) for j in range(4)]).to_csv(OUT/"grade_fit.csv",index=False)
    return root,opt.x

def wilson(k,n):
    p=k/n
    u=norm.ppf(.975)
    centre=(p+u*u/(2*n))/(1+u*u/n)
    d=u*np.sqrt(p*(1-p)/n+u*u/(4*n*n))/(1+u*u/n)
    return [max(0.,centre-d),min(1.,centre+d)]

def simulate(e,s,a,g,target,B,seed):
    """Equal a for the two grade versus AI latent correlations, latent grade dependence g."""
    n=len(e)
    c=(g-a*a)/(1-a*a)
    assert abs(c)<1 and B%500==0
    rng=np.random.default_rng(seed)
    # Convert an ordering to the observed sorted midranks, preserving ties exactly.
    def std(x):
        r=rankdata(x)
        return np.sort((r-r.mean())/np.linalg.norm(r-r.mean()))
    xr,er,sr = [std(y) for y in (np.arange(n),e,s)]
    def assign(v,vals):
        y=np.empty_like(v)
        np.put_along_axis(y,np.argsort(v,axis=1),vals[None,:],axis=1)
        return y
    collected=[]
    for i in range(B//500):
        z,u,v = rng.standard_normal((3,500,n))
        le = a*z+np.sqrt(1-a*a)*u
        ls = a*z+np.sqrt(1-a*a)*(c*u+np.sqrt(1-c*c)*v)
        rx,re,rs = assign(z,xr),assign(le,er),assign(ls,sr)
        rows=np.c_[(rx*re).sum(1),(rx*rs).sum(1),(re*rs).sum(1)]
        if i==0:
            for col,latent,y in [(re,le,e),(rs,ls,s)]:
                assert np.all(np.bincount(np.unique(col[0],return_inverse=True)[1])==np.bincount(y))
                assert np.allclose(np.sort(col,axis=1),std(y))
            assert np.allclose(spearmanr(np.stack((rx[0],re[0],rs[0]),axis=1)).statistic[np.triu_indices(3,1)],rows[0])
        collected.append(rows)
    d = np.vstack(collected)
    gap=d[:,1]-d[:,0]
    q=np.quantile(gap,[.025,.5,.975])
    out=dict(n=n,replicates=B,seed=seed,latent_AI=a,latent_E_S=g,residual_E_S=c,
             mean_ep=d[:,0].mean(),mean_st=d[:,1].mean(),mean_E_S=d[:,2].mean(),
             observed_gap=target,mean_gap=gap.mean(),sd_gap=gap.std(ddof=1),
             lo_gap=q[0],median_gap=q[1],hi_gap=q[2])
    for prefix,k in [("directional",np.sum(gap>=target)),("absolute",np.sum(np.abs(gap)>=abs(target)))]:
        l,h=wilson(k,B)
        for key,value in zip(["count","fraction","mc_lo","mc_hi"],[k,k/B,l,h]):
            out[prefix+"_"+key]=value
    return out,gap

def null_runs(x,e,s):
    z=normal_scores(x)
    pe,ps=poly(z,e),poly(z,s)
    g,pc=calibrated(e,s)
    a=.5*(pe+ps)
    target=spearmanr(x,s).statistic-spearmanr(x,e).statistic
    assert abs(target-.14602331535136784)<1.e-12
    print("polyserial E S",pe,ps,"latent grades",g,pc,"target",target,flush=True)
    res=[]
    for i,(label,r,t) in enumerate([("calibrated",a,g),("AI_low",a-.10,g),("AI_high",a+.10,g),
                  ("grades_low",a,g-.10),("grades_high",a,min(g+.10,.985)),("polychoric",a,pc)]):
        row,gap = simulate(e,s,r,t,target,200000 if not i else 20000,SIM+i)
        res.append(dict(scenario=label,**row))
        print(label,row["mean_gap"],row["directional_count"],row["absolute_count"],flush=True)
        if not i:
            hist,b=np.histogram(gap,bins=np.arange(-.5,.505,.005))
            assert hist.sum()==len(gap)
            pd.DataFrame(dict(left=b[:-1],right=b[1:],frequency=hist)).to_csv(OUT/"null_histogram.csv",index=False)
        pd.DataFrame(res).to_csv(OUT/"simulations.csv",index=False)

def design(e,s):
    k=max(e.max(),s.max())
    return np.column_stack([np.ones(len(e))]+[(u==g).astype(float)
                                for u in (e,s) for g in range(1,k+1)])

def coef(x,e,s):
    """HC3 sandwich, Wald intervals and block tests, full additive categorical model."""
    X=design(e,s)
    inv=np.linalg.inv(X.T@X)
    b=inv@X.T@x
    h=((X@inv)*X).sum(axis=1)
    res=x-X@b
    assert h.max()<1 and np.allclose(X.T@res,0,atol=1.e-7)
    influence=(X@inv)*(res/(1-h))[:,None]
    cov=influence.T@influence
    se=np.sqrt(np.diag(cov))
    so=norm.ppf(.975)*se
    labels=["intercept"]+[f"{c}_{j}_vs_0" for c in ["ep","st"] for j in [1,2,3]]
    pd.DataFrame(dict(term=labels,estimate_pp=b,HC3_SE=se,lower=b-so,upper=b+so,
                      Wald_p=2*norm.sf(abs(b/se)))).to_csv(OUT/"coefficients.csv",index=False)
    tests=[]
    for label,idx in [("ep",slice(1,4)),("st",slice(4,7))]:
        W=b[idx]@np.linalg.solve(cov[idx,idx],b[idx])
        tests.append(dict(predictor=label,df=3,HC3_Wald=W,p=chi2.sf(W,3)))
    pd.DataFrame(tests).to_csv(OUT/"blocks.csv",index=False)

def r2(x,e,s):
    tss=((x-x.mean())**2).sum()
    def one(y):
        n=np.bincount(y)
        mu=np.bincount(y,weights=x)/np.maximum(1,n)
        return 1-((x-mu[y])**2).sum()/tss
    X=design(e,s)
    b,_,rank,_=np.linalg.lstsq(X,x,rcond=None)
    full=1-((x-X@b)**2).sum()/tss
    ep_only,st_only=one(e),one(s)
    assert full>=max(ep_only,st_only)-1.e-10
    return [full,ep_only,st_only,full-st_only,full-ep_only,st_only-ep_only,rank]

def bootstrap(x,e,s):
    coef(x,e,s)
    rng=np.random.default_rng(BOOT)
    idx=rng.integers(len(x),size=(NREP,len(x)))
    rm=['joint_R2','ep_only_R2','st_only_R2','ep_unique','st_unique','st_minus_ep_unique']
    def models(xx,ee,ss):
        z=normal_scores(xx)
        pe,ps=poly(z,ee),poly(z,ss)
        me,ms=poly(z,ee-(ee>1).astype(int)),poly(z,ss-(ss>1).astype(int))
        return [pe,ps,ps-pe,me,ms,ms-me]+r2(xx,ee,ss)
    est=np.array(models(x,e,s))
    print("Check point estimates",est,flush=True)
    vals=np.array([models(x[i],e[i],s[i]) for i in idx])
    assert np.isfinite(vals).all() and est[-1]==7
    lost=int((vals[:,-1]<7).sum())
    names=['ep_poly','st_poly','st_minus_ep_poly','ep_12_poly','st_12_poly','st_minus_ep_12_poly']+rm
    q=np.quantile(vals[:,:-1],[.025,.975],axis=0)
    tab=pd.DataFrame(dict(term=names,estimate=est[:-1],lower=q[0],upper=q[1],
                          n=len(x),B=NREP,seed=BOOT))
    tab.to_csv(OUT/"models.csv",index=False)
    (OUT/'rank_check.txt').write_text(f"Rank-deficient full categorical models retained: {lost}/{NREP}.\n",
                                      encoding="utf8")
    print(tab.round(6).to_string(index=False),lost,flush=True)

if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    source=Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parents[1]/"paired/cache/manual_paired.csv"
    x,e,s=read(source)
    null_runs(x,e,s)
    bootstrap(x,e,s)
