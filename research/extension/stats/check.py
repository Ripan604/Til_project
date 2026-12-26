"""Numerical checks for ordinal.py, without further downloads or profile selection."""
from ordinal import (HERE, OUT, read, design, normal_scores, poly, r2, cuts,
                     calibrated, rankdata, np, pd, sys, Path)
from scipy.stats import spearmanr
from scipy.special import log_ndtr
from scipy.optimize import minimize

def probit(z,y):
    """Check the correlation via a fixed-cut probit slope and log probabilities."""
    b=cuts(y)
    def obj(theta):
        beta=float(theta[0])
        eta=beta*z
        k=np.sqrt(1+beta**2)*b
        u=log_ndtr(k[y+1]-eta)
        l=log_ndtr(k[y]-eta)
        return -np.sum(u+np.log(-np.expm1(l-u)))
    sol=minimize(obj,[0.],method='BFGS',tol=1.e-5)
    v=sol.x[0]
    return v/np.sqrt(1+v*v)

if __name__=='__main__':
    source=Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parents[1]/"paired/cache/manual_paired.csv"
    x,e,s=read(source)
    z=normal_scores(x)
    assert np.allclose(z, -normal_scores(-x))
    for y in [e,s,e-(e>1),s-(s>1)]:
        val=poly(z,y)
        assert np.isclose(val,probit(z,y),atol=2.e-6)
        assert np.isclose(val,poly(-z,y.max()-y))
    # HC3 is the uncentred sum of squared deletion shifts when each deletion is full rank.
    X=design(e,s)
    fit=np.linalg.lstsq(X,x,rcond=None)[0]
    sq=[]
    for j in range(len(x)):
        keep=np.arange(len(x))!=j
        b=np.linalg.lstsq(X[keep],x[keep],rcond=None)[0]
        sq.append((b-fit)**2)
    derived_se=np.sqrt(np.sum(sq,axis=0))
    c=pd.read_csv(OUT/'coefficients.csv')
    assert np.allclose(c.estimate_pp,fit) and np.allclose(c.HC3_SE,derived_se)
    # Between-category sums of squares should equal the two reduced regression R2 values.
    st0=np.linalg.lstsq(X[:,:4],x,rcond=None)[0]
    ep0=np.linalg.lstsq(X[:,[0,4,5,6]],x,rcond=None)[0]
    ep=np.corrcoef(X[:,:4]@st0,x)[0,1]**2
    st=np.corrcoef(X[:,[0,4,5,6]]@ep0,x)[0,1]**2
    assert np.allclose(r2(x,e,s)[1:3],[ep,st])
    sim=pd.read_csv(OUT/'simulations.csv').set_index('scenario')
    row=sim.loc['calibrated']
    assert abs(row.mean_E_S-spearmanr(e,s).statistic)<.003
    assert np.allclose([row.latent_E_S,sim.loc['polychoric'].latent_E_S],calibrated(s,e,write_table=False))
    cells=pd.read_csv(OUT/'grade_fit.csv')
    assert np.array_equal(cells.pivot(index='ep',columns='st',values='observed').values,pd.crosstab(e,s).values)
    assert np.allclose(cells.groupby('ep').expected.sum(),np.bincount(e))
    assert np.allclose(cells.groupby('st').expected.sum(),np.bincount(s))
    assert np.allclose(sim['directional_count']/sim.replicates,sim['directional_fraction'])
    assert np.allclose(sim['absolute_count']/sim.replicates,sim['absolute_fraction'])
    models=pd.read_csv(OUT/'models.csv').set_index('term')
    assert np.allclose(models.loc[['joint_R2','ep_only_R2','st_only_R2','ep_unique','st_unique',
                                   'st_minus_ep_unique'],'estimate'],r2(x,e,s)[:-1])
    assert np.isclose(models.loc['st_minus_ep_poly','estimate'],poly(z,s)-poly(z,e))
    assert np.isclose(models.loc['st_minus_ep_12_poly','estimate'],poly(z,s-(s>1))-poly(z,e-(e>1)))
    print("Independent probit, deletion HC3, reduced models, simulation and aggregate checks passed.")
