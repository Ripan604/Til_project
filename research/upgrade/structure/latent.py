"""Limited-information ordinal factor audit. Resample and refit by patient.
See ADDENDUM.md for the prospective choices. No personally identifying output.
"""
from inputs import *
from scipy.special import ndtr,ndtri
from scipy.optimize import least_squares
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from time import perf_counter
KEYS = {"CD3E":"ENSG00000198851.10","CD8A":"ENSG00000153563.16",
        "CD3D":"ENSG00000167286.10","CD8B":"ENSG00000172116.23","PTPRC":"ENSG00000081237.20"}
NAMES=[*KEYS,'X','E','S']
INF=12.
LIMIT=.995
I,J=np.triu_indices(8,1)
EYES=np.eye(8)
G,W=leggauss(20)
G2,W2=leggauss(36)
HIGH=np.sqrt(2*np.pi)
def source():
    path=root/'extension/rna/cache/extract.json'
    assert digest(path)=='77c61e3fbdeccf4e2ec4c7016fb4fd2b45dbb6ed1c50a874e3f8f479e2c5303b'
    samples,columns,vals=json.loads(path.read_bytes())
    rna=pd.DataFrame(np.array(vals).T,index=samples,columns=columns)[list(KEYS.values())]
    rna.columns=list(KEYS)
    x=rna[rna.index.str[13:15]=='01'].sort_index()
    r=x.groupby(x.index.str[:12]).mean()
    d=get()[['TIL_pct','TIL_grade','stromal_grade']]
    y=r.join(d,how='inner',validate='1:1').sort_index().to_numpy(float)
    assert y.shape==(391,8) and np.isfinite(y).all()
    return y
def onehot_grades(y):
    return (y[:,6:,None]==np.arange(4)).reshape(len(y),8).astype(float)
def normalise(y,w):
    # Mid-distribution normal scores learned on weighted training rows only.
    b,n=w.shape
    z=np.empty((b,n,6))
    size=w.sum(axis=1,keepdims=True)
    for j in range(6):
        v=y[:,j];order=v.argsort()
        cs=np.c_[np.zeros(b),np.cumsum(w[:,order],axis=1)]
        u=(cs[:,np.searchsorted(v[order],v,side='left')]+cs[:,np.searchsorted(v[order],v,side='right')])/2
        z[:,:,j]=ndtri(np.minimum(size-.5,np.maximum(.5,u))/size)
    mu=np.einsum('bn,bnk->bk',w,z)/size
    z-=mu[:,None,:]
    denom=np.sqrt(np.einsum('bn,bnk,bnk->bk',w,z,z)/size)
    z/=denom[:,None,:]
    return z
def polycov(cuts,r):
    # Covariance of thresholded scores 0..3 via Plackett integral in arcsine coordinates.
    s=np.arcsin(r)[:,None]
    a=cuts[:,0,:,None].reshape(-1,3,1,1)
    b=cuts[:,1,:,None].reshape(-1,1,3,1)
    p=np.sin(s*(G[None,:]+1)/2)[:,None,None,:]
    ex=(2*p*a*b-a*a-b*b)/(2*(1-p*p))
    return ((np.exp(ex).sum(axis=(1,2))@W)*s[:,0])/(4*np.pi)
def targets(y,w):
    b=len(w);z=normalise(y,w);size=w.sum(axis=1)
    shape=(w@onehot_grades(y)).reshape(b,2,4)
    cuts=ndtri(np.cumsum(shape+.5,axis=2)[:,:,:3]/(size+2)[:,None,None])
    atten=(np.exp(-.5*cuts*cuts)/HIGH).sum(axis=2)
    C=np.empty((b,8,8));zwt=(z*w[:,:,None]).transpose(0,2,1)
    C[:,:6,:6]=(zwt@z)/size[:,None,None]
    C[:,:6,6:]=(zwt@y[:,6:])/size[:,None,None]/atten[:,None,:]
    C[:,6:,:6]=C[:,:6,6:].transpose(0,2,1)
    mean=(w@y[:,6:])/size[:,None]
    obs=(w@(y[:,6]*y[:,7]))/size-mean[:,0]*mean[:,1]
    lo=np.full(b,-.995);hi=-lo
    for _ in range(31):
        mid=(lo+hi)/2
        small=polycov(cuts,mid)<obs
        lo=np.where(small,mid,lo);hi=np.where(small,hi,mid)
    C[:,6,7]=C[:,7,6]=(lo+hi)/2
    C[:,6,6]=C[:,7,7]=1.
    return z,cuts,C
def profiled(L,C,alt,jac=False):
    free=np.array([(0,2),(1,3)]+([(5,7)] if alt else []))
    ii,jj=free.T
    idx=np.array([np.where((I==i)&(J==j))[0][0] for i,j in free])
    gap=L[:,I]*L[:,J]-C[:,I,J]
    var=1.-L*L
    sd=np.sqrt(var[:,ii]*var[:,jj])
    a=np.clip(-gap[:,idx]/sd,-LIMIT,LIMIT)
    gap[:,idx]+=a*sd
    if not jac:return np.sum(gap*gap,axis=1),a
    part_i=L[:,J].copy();part_j=L[:,I].copy()
    part_i[:,idx]=np.where(abs(a)<LIMIT,0,part_i[:,idx]-a*sd*L[:,ii]/var[:,ii])
    part_j[:,idx]=np.where(abs(a)<LIMIT,0,part_j[:,idx]-a*sd*L[:,jj]/var[:,jj])
    A=part_i[:,:,None]*EYES[I]+part_j[:,:,None]*EYES[J]
    return gap,A
def fitted(L,a):
    C=L[:,:,None]*L[:,None,:];C[:,np.arange(8),np.arange(8)]=1.
    var=1.-L*L
    for j,(k,h) in enumerate([(0,2),(1,3),(5,7)][:a.shape[1]]):
        C[:,k,h]+=a[:,j]*np.sqrt(var[:,k]*var[:,h])
        C[:,h,k]=C[:,k,h]
    return C
def reference(C,alt,initial=None):
    n=10+int(alt)
    def fun(p):
        cov=fitted(p[:8][None],p[8:][None])[0]
        return cov[I,J]-C[I,J]
    res=least_squares(fun,np.r_[np.full(5,.8),.3,.4,.4,np.zeros(n-8)] if initial is None else initial,
        bounds=(-LIMIT,LIMIT),ftol=1e-12,xtol=1e-12,gtol=1e-12,max_nfev=500)
    assert res.success
    return res.x,2*res.cost,np.linalg.matrix_rank(res.jac)
def solve(C,alt):
    b=len(C)
    L=np.tile([.8]*5+[.3,.4,.4],(b,1))
    done=np.zeros(b,bool);fallback=0
    for it in range(25):
        ids=np.where(~done)[0]
        if not len(ids):break
        q=C[ids];l=L[ids]
        g,A=profiled(l,q,alt,True)
        H=A.transpose(0,2,1)@A
        grad=np.einsum('bn,bnk->bk',g,A)
        active=((l>=LIMIT-1e-12)&(grad<0))|((l<=-LIMIT+1e-12)&(grad>0))
        mask=(~active).astype(float)
        H=H*mask[:,None,:]*mask[:,:,None]+(active+.00000001)[:,None,:]*EYES
        step=np.linalg.solve(H,(grad*mask)[:,:,None])[:,:,0]
        done[ids[np.max(np.abs(grad*mask),axis=1)<1e-8]]=True
        l2=np.clip(l-step,-LIMIT,LIMIT)
        prev=(g*g).sum(axis=1)
        for j in range(9):
            worse=profiled(l2,q,alt)[0]>prev+1e-14
            if not worse.any():break
            l2[worse]=(l[worse]+l2[worse])/2
        L[ids]=l2
    for k in np.where(~done)[0]:
        fallback+=1
        try:
            fit,sse,rank=reference(C[k],alt)
            L[k]=fit[:8]
            done[k]=rank==len(fit)
        except Exception:pass
    L[L[:,0]<0]*=-1
    err,alpha=profiled(L,C,alt)
    R=fitted(L,alpha)
    boundary=(np.max(np.abs(np.c_[L,alpha]),axis=1)>=LIMIT-1e-7)
    root=np.linalg.eigvalsh(R)[:,0]
    # Full rank of Jacobian of unprofiled model under reparameterisation as residual covariance.
    A=L[:,J,None]*EYES[I]+L[:,I,None]*EYES[J]
    for k,h in [(0,2),(1,3),(5,7)][:alpha.shape[1]]:
        A[:,(I==k)&(J==h),:]=0
    identifiable=np.linalg.eigvalsh(A.transpose(0,2,1)@A)[:,0]>1e-10
    valid=done & identifiable & (root>0) & np.isfinite(err)
    return R,np.c_[L,alpha],err,valid,boundary,fallback
def rectangle(lo,hi,r):
    # Integrate over the first grade's latent normal variable. Clip only tails beyond +/-12.
    a=np.maximum(lo[:,:,0],-INF);b=np.minimum(hi[:,:,0],INF)
    x=.5*((b-a)[:,:,None]*G2+(a+b)[:,:,None])
    h=r[:,None,None]*x
    sd=np.sqrt(1-r*r)[:,None,None]
    c=(lo[:,:,1,None]-h)/sd;d=(hi[:,:,1,None]-h)/sd
    prob=np.where(c>0,ndtr(-c)-ndtr(-d),ndtr(d)-ndtr(c))
    return ((np.exp(-x*x/2)*prob)@W2)*(.5/HIGH)*(b-a)
def conditional(R,z,cuts,grades,include_x):
    k=6 if include_x else 5
    slopes=np.linalg.solve(R[:,:k,:k],R[:,:k,6:])
    var=R[:,6:,6:]-R[:,6:,:k]@slopes
    sd=np.sqrt(var[:,[0,1],[0,1]])
    mean=z[:,:,:k]@slopes
    corr=var[:,0,1]/(sd[:,0]*sd[:,1])
    bounds=np.pad(cuts,((0,0),(0,0),(1,1)),constant_values=(-np.inf,np.inf))
    lo=(bounds[:,[0,1],grades]-mean)/sd[:,None,:]
    hi=(bounds[:,[0,1],grades+1]-mean)/sd[:,None,:]
    return lo,hi,corr
def logscore(R,z,cuts,grades):
    slopes=np.linalg.solve(R[:,:5,:5],R[:,:5,5,None])
    mu=(z[:,:,:5]@slopes)[:,:,0]
    var=(1.-(R[:,5,None,:5]@slopes)[:,0,0])[:,None]
    normal=-.5*(np.log(2*np.pi*var)+(z[:,:,5]-mu)**2/var)
    numerator=rectangle(*conditional(R,z,cuts,grades,True))
    denom=rectangle(*conditional(R,z,cuts,grades,False))
    assert np.all(numerator>0) and np.all(denom>0)
    return normal+np.log(numerator/denom)


def check_quad(R,z,cuts,grades):
    diff=[]
    for usex in (True,False):
        lo,hi,r=conditional(R,z,cuts,grades,usex)
        val=rectangle(lo,hi,r)
        for i,(a,b) in enumerate(zip(lo[0],hi[0])):
            sd=np.sqrt(1-r[0]**2)
            def fun(t):
                return np.exp(-.5*t*t)/HIGH*(ndtr((b[1]-r[0]*t)/sd)-ndtr((a[1]-r[0]*t)/sd))
            ref=quad(fun,a[0],b[0],epsabs=1e-12)[0]
            diff.append(abs(ref-val[0,i]))
    return float(max(diff))
def evaluate(y,w,fold,details=False):
    b=len(w)
    base=np.zeros(b);extended=np.zeros(b)
    ok0=np.ones(b,bool);ok1=ok0.copy()
    flags=np.zeros((b,6,2),bool);fallback=0;records=[]
    for k in range(-1,5):
        m=(fold==k)
        z,t,C=targets(y,w*(~m))
        if k>=0:
            z=z[:,m,:];grades=y[m,6:].astype(int)
        both=[]
        for alt in (False,True):
            R,params,ss,valid,edge,fall=solve(C,alt)
            fallback+=fall;flags[:,k+1,int(alt)]=edge
            if k==-1:
                ok0&=valid
                if alt:resid=params[:,-1]
            else:
                ok1&=valid
                l=logscore(R,z,t,grades);avg=np.sum(l*w[:,m],axis=1)
                if alt:extended+=avg
                else:base+=avg
            if details:
                pp,ref,rank=reference(C[0],alt)
                assert abs(ss[0]-ref)<1e-8,(k,alt,ss[0],ref)
                assert rank==len(pp)
                dct=dict(fold=int(k),test_n=int(m.sum()),model='residual' if alt else 'shared',sse=float(ss[0]),
                    rms_offdiag=float(np.sqrt(ss[0]/28)),reference_SSE_error=float(abs(ss[0]-ref)),
                    jacobian_rank=int(rank),min_eigen=float(np.linalg.eigvalsh(R[0])[0]),
                    valid=bool(valid[0]),boundary=bool(edge[0]))
                if k>=0:
                    dct.update(mean_log_score=float(avg[0]/m.sum()),max_quad_error=check_quad(R,z,t,grades))
                dct.update({s:float(v) for s,v in zip([*NAMES,'e_CD3','e_CD8','e_XS'],params[0])})
                records.append(dct)
            both.append(ss)
        assert np.all((both[1]-both[0])[valid]<1e-5)
    scores=np.c_[resid,base/len(y),extended/len(y),(extended-base)/len(y)]
    scores[~ok0,0]=np.nan;scores[~ok1,1:]=np.nan
    return scores,flags,fallback,records
def run(B=10000,group=100):
    fold=folds()
    assert json.loads((out/'folds.json').read_bytes())['folds']==fold.tolist()
    y=source();rand=rng(25122603,1)
    pt,ed,fi,rows=evaluate(y,np.ones((1,len(y))),fold,True)
    print('full fits',rows[0],rows[1],flush=True)
    print('points',pt,'boundary',ed.sum(),'fallback',fi,flush=True)
    print('max quad error',max(r.get('max_quad_error',0.) for r in rows),flush=True)
    pd.DataFrame(rows).to_csv(out/'factor_fits.csv',index=False)
    if not B:return
    start=perf_counter();samples=[];edges=[];falls=0
    for i in range(0,B,group):
        b=min(group,B-i)
        w=np.zeros((b,len(y)))
        for k in range(5):
            use=fold==k;n=int(use.sum())
            indices=rand.integers(n,size=(b,n))
            w[:,use]=np.bincount((indices+np.arange(b)[:,None]*n).ravel(),minlength=b*n).reshape(b,n)
        vals,edge,fall,_=evaluate(y,w,fold)
        samples.append(vals);edges.append(edge);falls+=fall
        if i%1000==0:print(i+b,'elapsed',round(perf_counter()-start,1),flush=True)
    zz=np.vstack(samples);ee=np.concatenate(edges)
    lower,upper=np.nanpercentile(zz,[2.5,97.5],axis=0)
    outdic=dict(n=len(y),B=B,fold_sizes=np.bincount(fold).tolist(),valid_resid=int(np.isfinite(zz[:,0]).sum()),
        valid_cv=int(np.isfinite(zz[:,3]).sum()),boundary_resid=int(ee[:,0].any(axis=1).sum()),
        boundary_cv=int(ee[:,1:].any(axis=(1,2)).sum()),boundary_fits=int(ee.sum()),
        slow_solver_fits=falls,fit_count=B*12)
    for j,m in enumerate(('residual','base','extended','difference')):
        outdic[m]=dict(estimate=pt[0,j],low=lower[j],high=upper[j])
    print(outdic,flush=True)
    if B==10000:dump('factor_summary.json',outdic)
if __name__=='__main__':run()