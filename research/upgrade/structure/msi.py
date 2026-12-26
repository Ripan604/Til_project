"""Exact jackknife studentisation, re-permutation and copula size/power."""
from inputs import *
from scipy.special import ndtr, ndtri
from scipy import integrate,optimize
from scipy.stats import rankdata,spearmanr
B=10000
cols=['TIL_pct','TIL_grade','stromal_grade']
def ranks(x):
    r=rankdata(x,axis=1);r-=r.mean(axis=1,keepdims=True)
    with np.errstate(invalid='ignore'):
        r/=np.linalg.norm(r,axis=1,keepdims=True)
    return (r[:,:,0]*(r[:,:,2]-r[:,:,1])).sum(axis=1)
def boot(x,rng,n=B):
    return np.concatenate([ranks(x[rng.integers(len(x),size=(min(n-k,150),len(x)))]) for k in range(0,n,150)])
def rho_jack_sorted(y):
    # On deleting row j the score ranks of every later row drop by one.
    # Update their grade-specific rank sums, and recalculate the tied grade ranks.
    m,n=y.shape
    ind=(y[:,:,None]==np.arange(4)).astype(np.int32)
    pos=np.arange(n,dtype=float)
    n0=ind.sum(axis=1,dtype=np.int32)
    x0=np.einsum('bnk,n->bk',ind,pos)
    def corr(count,sums,N):
        mid=count.cumsum(axis=-1)-0.5*count-0.5*N
        cross=np.sum(mid*sums,axis=-1)
        with np.errstate(invalid='ignore',divide='ignore'):
            return cross/np.sqrt(np.sum(mid*mid*count,axis=-1)*(N*(N*N-1)/12))
    point=corr(n0,x0,n)
    after=n0[:,None,:]-np.cumsum(ind,axis=1,dtype=np.int32)
    loo=corr(n0[:,None,:]-ind,x0[:,None,:]-ind*pos[None,:,None]-after,n-1)
    return point,loo
def jk(a):
    m,n,_=a.shape
    z=np.take_along_axis(a[:,:,1:],np.argsort(a[:,:,0],axis=1)[:,:,None],axis=1)
    pe,e=rho_jack_sorted(z[:,:,0]); ps,s=rho_jack_sorted(z[:,:,1])
    return ps-pe, np.var(s-e,axis=1)*(n-1)
def comparison(a,b):
    v1,se1=jk(a);v2,se2=jk(b)
    return (v1-v2)/np.sqrt(se1+se2),v1-v2
def check(a):
    d,v=jk(a[None])
    assert np.allclose(d,ranks(a[None]),rtol=0,atol=1e-12)
    zz=np.array([np.delete(a,j,axis=0) for j in range(len(a))])
    assert np.allclose((len(a)-1)*ranks(zz).var(),v,rtol=0,atol=1e-12)
    assert np.isclose(spearmanr(a[:,0],a[:,2]).statistic-spearmanr(a[:,0],a[:,1]).statistic,d[0])
def wilson(x,n):
    z=ndtri(.975);r=x/n;mu=(r+z*z/(2*n))/(1+z*z/n)
    err=z*np.sqrt(r*(1-r)/n+z*z/(4*n*n))/(1+z*z/n)
    return mu-err,mu+err
def estimate_latent(prob,target):
    # Cov(U, E) with U=Phi(X) and E the mid-fractional grade rank.
    mid=np.cumsum(prob)-prob/2
    sd=np.sqrt(np.dot(prob,(mid-.5)**2)/12)
    cuts=ndtri(prob.cumsum()[:-1])
    def f(r):
        return sum(w*integrate.quad(lambda t: (ndtr(t*r/np.sqrt(2-r*r))-.5)*np.exp(-t*t/2)/np.sqrt(2*np.pi),c,np.inf,epsabs=1e-11)[0] for c,w in zip(cuts,np.diff(mid)))/sd-target
    return optimize.brentq(f,-.99,.99)
def structure(freq,delta):
    e=estimate_latent(freq[0],.30-delta/2)
    s=estimate_latent(freq[1],.30+delta/2)
    return np.linalg.cholesky([[1,e,s],[e,1,.60],[s,.60,1]]).T
def simulate(rg,freq,delta):
    cuts=ndtri(freq.cumsum(axis=1)[:,:-1])
    A=structure(freq,delta);C=structure(freq,0.)
    def sample(size,f):
        X=rg.standard_normal(size)@f
        for k in range(2):
            X[:,:,1+k]=np.searchsorted(cuts[k],X[:,:,1+k])
        return X
    tests=[]
    for i in range(0,B,100):
        tests.append(comparison(sample((100,61,3),A),sample((100,302,3),C)))
    return np.concatenate(tests,axis=1)
def interaction():
    d=get()
    a=d.loc[d.MSI.isin(['MSI-H','MSI-H/POLE']),cols].to_numpy(float)
    b=d.loc[d.MSI.eq('MSS'),cols].to_numpy(float)
    assert len(a)==61 and len(b)==302
    check(a);check(b)
    point,obs=comparison(a[None],b[None])
    x=np.vstack((a,b));rg=rng(25122605,0);tests=[]
    for k in range(0,B,100):
        v=x[rg.permuted(np.broadcast_to(np.arange(len(x)),(100,len(x))),axis=1)]
        tests.extend(comparison(v[:,:61],v[:,61:])[0])
    valid=np.isfinite(tests)
    count=int((np.abs(tests)>=abs(point[0])-1e-12).sum())
    p=(1+count)/(1+int(valid.sum()))
    rg=rng(25122605,1);draws=boot(a,rg)-boot(b,rg)
    low,high=np.nanpercentile(draws,[2.5,97.5])
    result=dict(high=len(a),stable=len(b),msi_other=len(d)-len(a)-len(b),estimate=obs[0],low=low,high_limit=high,
        boot_valid=int(np.isfinite(draws).sum()),studentised=point[0],SE=obs[0]/point[0],permutations=B,permutations_valid=int(valid.sum()),extreme=count,p_two_sided=p,holm_singleton=p)
    print(result,flush=True)
    dump('interaction.json',result)
    freq=np.stack([np.bincount(x[:,i].astype(int),minlength=4) for i in [1,2]])/len(x)
    null=simulate(rng(25122605,2),freq,0.)
    cutoff=np.nanquantile(np.abs(null[0]),.95)
    dump('copula.json',dict(frequencies=freq.tolist(),cutoff=cutoff,null_valid=int(np.isfinite(null[0]).sum()),reps=B))
    output=[]
    for i,delta in enumerate([0.,.05,.1,.2,.3]):
        ts,diffs=simulate(rng(25122605,3+i),freq,delta)
        valid=np.isfinite(ts);num=int(valid.sum())
        reject=int((np.abs(ts[valid])>cutoff).sum())
        l,h=wilson(reject,num)
        cov=structure(freq,delta);cov=cov.T@cov
        row=dict(target=delta,latent_ep=cov[0,1],latent_st=cov[0,2],latent_ES=cov[1,2],
           average_observed=np.nanmean(diffs),valid=num,rejected=reject,proportion=reject/num,mc_low=l,mc_high=h)
        print(row,flush=True)
        output.append(row)
    pd.DataFrame(output).to_csv(out/'power.csv',index=False)
if __name__=='__main__':interaction()
