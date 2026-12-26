"""Independent arithmetic checks on saved outputs and direct numerical cross-checks."""
from inputs import *
from msi import cols,jk,ranks
from latent import source,targets,polycov,solve,reference
from scipy.special import ndtri
from scipy.stats import rankdata,t
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
def check_meta():
    z=pd.read_csv(out/'sites.csv')
    r=json.loads((out/'heterogeneity.json').read_bytes())
    assert z.n.sum()==392 and z.omitted_valid.min()==10000
    assert np.isclose(z.omitted_D.min(),r['omitted_min']) and np.isclose(z.omitted_D.max(),r['omitted_max'])
    z=z[z.included]; k=len(z); v=z.SE.to_numpy()**2; y=z.D.to_numpy()
    # REML expressed via k−1 contrasts against last site. No transformed weights.
    a=np.c_[np.eye(k-1),-np.ones(k-1)];d=a@y
    def fun(x):
        V=(a*(v+x))@a.T
        return np.linalg.slogdet(V)[1]+d@np.linalg.solve(V,d)
    x=minimize_scalar(fun,method='bounded',bounds=(0,4),options={'xatol':1e-12})
    assert x.success and abs(x.x-r['tau2'])<1e-7
    T=1/(v+x.x)
    mu=np.average(y,weights=T)
    q=np.sqrt(np.average((y-mu)**2,weights=T)/(k-1))
    assert abs(mu-r['estimate'])<1e-7
    np.testing.assert_allclose([mu-q*t.ppf(.975,k-1),mu+q*t.ppf(.975,k-1)],[r['HK']['lower'],r['HK']['upper']],atol=1e-7)
    print('REML contrast likelihood and HK verification passed.')
def check_ordinal():
    y=source()
    w=np.ones((1,len(y)))
    z,t0,c=targets(y,w)
    a=ndtri((rankdata(y[:,:6],axis=0)-.5)/len(y))
    np.testing.assert_allclose(z[0],(a-a.mean(axis=0))/a.std(axis=0),atol=1e-12)
    # Check the bivariate cross-covariance integral by direct conditional normal integration.
    r=c[0,6,7];s=np.sqrt(1-r*r)
    from scipy.special import ndtr
    val=sum(quad(lambda x:np.exp(-x*x/2)/np.sqrt(2*np.pi)*(ndtr((r*x-b)/s)-ndtr(-b)),a,np.inf,epsabs=1e-12)[0]
            for a in t0[0,0] for b in t0[0,1])
    assert abs(val-polycov(t0,np.array([r]))[0])<1e-9
    # Training-only transforms cannot change on perturbing test values.
    hold=folds()==3
    y2=y.copy();y2[hold,:6]=-y2[hold,:6]-1.
    w[:,hold]=0.
    zz,tc,c=targets(y,w)
    zz2,tc2,c2=targets(y2,w)
    np.testing.assert_allclose(zz[:,~hold],zz2[:,~hold],atol=1e-12)
    np.testing.assert_allclose(tc,tc2,atol=1e-12)
    np.testing.assert_allclose(c,c2,atol=1e-12)
    rec=pd.read_csv(out/'factor_fits.csv')
    assert len(rec)==12 and rec.valid.all() and not rec.boundary.any()
    assert rec.reference_SSE_error.max()<1e-8 and rec.max_quad_error.max()<1e-9
    # Cross-check independent bounded nonlinear least-squares fits on weighted resamples.
    gen=rng(25122603,20); n=len(y)
    w=gen.multinomial(n,np.full(n,1/n),size=10)
    cc=targets(y,w)[2]
    errors=[]
    for alt in [True,False]:
        R,params,sse,ok,edge,_=solve(cc,alt)
        assert ok.all()
        for i in range(len(cc)):
            t=reference(cc[i],alt)
            errors.append(abs(sse[i]-t[1]))
    assert max(errors)<1e-8
    print('Normal scores, training-only transforms, two ordinal integral checks and 20 additional solver checks passed. Max SSE difference',max(errors))
    p=out/'factor_summary.json'
    if p.exists():
        results=json.loads(p.read_bytes())
        for name,key in [('shared','base'),('residual','extended')]:
            use=rec[(rec.fold>=0)&(rec.model==name)]
            value=np.average(use.mean_log_score,weights=use.test_n)
            assert abs(results[key]['estimate']-value)<1e-12
        assert abs(results['difference']['estimate']-results['extended']['estimate']+results['base']['estimate'])<1e-12
        print('Held-out conditional log scores verified.')
def check_msi():
    a=get()
    probs=json.loads((out/'interaction.json').read_bytes())
    se=0;point=0
    for k,m in [(1,a.MSI.isin(['MSI-H','MSI-H/POLE'])),(-1,a.MSI.eq('MSS'))]:
        x=a.loc[m,cols].to_numpy()
        direct=ranks(np.array([np.delete(x,i,axis=0) for i in range(len(x))]))
        se+=direct.var(ddof=0)*(len(x)-1)
        point+=k*ranks(x[None])[0]
    assert abs(np.sqrt(se)-probs['SE'])<1e-9 and abs(point-probs['estimate'])<1e-9
    assert (probs['extreme']+1)/(probs['permutations_valid']+1)==probs['p_two_sided']
    power=pd.read_csv(out/'power.csv')
    assert np.all(power.valid==10000) and (power.average_observed-power.target).abs().max()<.005
    print('Direct jackknife, signed contrast, plus-one tail and power calibration passed.')
if __name__=='__main__':
    check_msi(); check_meta(); check_ordinal()

