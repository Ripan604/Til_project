"""Tissue-source sensitivity and random effects, with conditional valid-draw counts."""
from inputs import *
from msi import ranks,cols
from scipy.stats import t
from scipy.optimize import minimize_scalar
def estimate(x,random,B=10000):
    if np.any(np.ptp(x,axis=0)==0):
        return [np.nan]*4+[0]
    z=x[x[:,0].argsort(),1:].astype(int);n=len(z)
    def corr(w):
        # integer multiplicities implement ordinary patient bootstrap with exact midranks
        a=w.cumsum(axis=1)-.5*w-.5*n
        ww=w*a
        denom=np.sum(ww*a,axis=1)
        vals=[]
        for g in z.T:
            counts=w@np.eye(4)[g]
            b=(np.cumsum(counts,axis=1)-counts/2-.5*n)[:,g]
            with np.errstate(divide='ignore',invalid='ignore'):
                vals.append(np.sum(ww*b,axis=1)/np.sqrt(denom*np.sum(w*b*b,axis=1)))
        return vals[1]-vals[0]
    pt=float(ranks(x[None])[0])
    assert abs(pt-corr(np.ones((1,n)))[0])<1e-10
    b=[]
    for k in range(0,B,500):
        idx=random.integers(n,size=(500,n))
        counts=np.bincount((idx+n*np.arange(500)[:,None]).ravel(),minlength=500*n).reshape(500,n).astype(float)
        vals=corr(counts)
        if not k:
            np.testing.assert_allclose(vals[:5],ranks(x[x[:,0].argsort()][idx[:5]]),atol=1e-12,equal_nan=True)
        b.append(vals)
    vals=np.concatenate(b);valid=vals[np.isfinite(vals)]
    return [pt,*np.quantile(valid,[.025,.975]),valid.std(ddof=1),len(valid)]
def reml(y,v):
    k=len(v)
    def stats(tau2):
        w=1/(v+tau2)
        mu=w@y/w.sum()
        Q=w@((y-mu)**2)
        return .5*(-np.log(w).sum()+np.log(w.sum())+Q),mu,Q,1/w.sum()
    # Find all interior minima on a fine grid plus exact zero boundary.
    grid=np.r_[0.,np.geomspace(1e-10,100,1001)]
    ll=np.array([stats(g)[0] for g in grid])
    candidates=[0.]
    for i in np.nonzero((ll[:-2]>ll[1:-1])&(ll[2:]>ll[1:-1]))[0]:
        opt=minimize_scalar(lambda x:stats(x)[0],bounds=(grid[i],grid[i+2]),method='bounded',options={'xatol':1e-13})
        assert opt.success
        candidates.append(float(opt.x))
    tau2=min(candidates,key=lambda x:stats(x)[0])
    value,mu,Q,V=stats(tau2)
    result=dict(estimate=mu,sites=k,tau2=tau2,tau=np.sqrt(tau2),Q_fixed=stats(0)[2],Q_REML=Q,hk_scale=Q/(k-1))
    for key,scale in [('HK',Q/(k-1)),('modified',max(1.,Q/(k-1)))]:
        se=np.sqrt(V*scale);c=t.ppf(.975,k-1)*se
        pp=t.ppf(.975,k-2)*np.sqrt(tau2+se*se)
        result[key]=dict(lower=mu-c,upper=mu+c,pred_low=mu-pp,pred_high=mu+pp,se=se)
    return result
def main():
    d=get()
    labels=d.index.str.split('-').str[1].to_numpy()
    data=d[cols].to_numpy(float);random=rng(25122606)
    records=[]
    for code in sorted(set(labels)):
        u=labels==code
        site=estimate(data[u],random);omit=estimate(data[~u],random)
        r=dict(site=code,n=int(u.sum()),D=site[0],lower=site[1],upper=site[2],SE=site[3],valid=site[4],
            included=bool(u.sum()>=10 and np.isfinite(site[3]) and site[3]>0),unstable=bool(site[4]<9900),
            omitted_D=omit[0],omitted_low=omit[1],omitted_high=omit[2],omitted_valid=omit[4])
        records.append(r)
    z=pd.DataFrame(records)
    z.to_csv(out/'sites.csv',index=False)
    elig=z[z.included]
    r=reml(elig.D.to_numpy(),elig.SE.to_numpy()**2)
    r.update(total_sites=len(z),n_sites_undefined=int(z.D.isna().sum()),n_covered=int(elig.n.sum()),
       eligible_unstable=int(elig.unstable.sum()),omitted_min=z.omitted_D.min(),omitted_max=z.omitted_D.max(),
       smallest_site=int(z.n.min()),largest_site=int(z.n.max()),pooled=float(ranks(data[None])[0]))
    print(r)
    dump('heterogeneity.json',r)
if __name__=='__main__':main()
