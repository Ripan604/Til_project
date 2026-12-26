"""Independent explicit risk sets, nuisance-adjusted event-time tests and numerical verification."""
from fit import data,design,CACHE,OUT,save,solve,np,pd,B
from scipy.optimize import root
from scipy.stats import chi2

def riskset(a,d,kind='log',rank=False):
    times,f,strata=a[:,:3].T
    x=a[:,3:]
    events=times[f==1]
    blocks=[]
    for t in np.unique(events):
        time=np.log((t+30)/395.25) if kind=='log' else float(t>730.5)
        z=(np.mean(events<t)+np.mean(events==t)*.5)-.5
        for h in np.unique(strata[(times==t)&(f==1)]):
            keep=(times>=t)&(strata==h)
            observed=(times[keep]==t)&(f[keep]==1)
            m=x[keep]
            terms=np.column_stack((m,m[:,:d]*time,m*z if rank else m[:,:0]))
            n=observed.sum()
            for j in range(n):
                adj=np.log1p(-(j/n)*observed)
                blocks.append((terms,terms[observed].mean(0),adj))
    return blocks

def efron(blocks,b,ridge):
    ll=-.5*(ridge*b)@b;u=-ridge*b;info=np.diag(ridge)
    for X,ref,adj in blocks:
        v=X@b+adj
        scale=v.max();w=np.exp(v-scale);z=w.sum();w/=z
        mu=w@X
        ll+=ref@b-(np.log(z)+scale)
        u+=ref-mu
        centered=X-mu
        info+=centered.T@(w[:,None]*centered)
    return ll,u,info
def refit(a,d,ridge,kind='log'):
    k=a.shape[1]-3; pen=np.r_[np.zeros(k),np.full(d,ridge,dtype=float)]
    blocks=riskset(a,d,kind)
    def fun(b):
        ll,u,info=efron(blocks,b,pen)
        return u,-info
    res=root(fun,np.zeros(k+d),jac=True,method='hybr',options={'xtol':1.e-11})
    assert np.max(abs(res.fun))<1.e-7
    return res.x,pen,blocks
def score(a,terms,b,d,tag,records,raw=False):
    # Efficient score projection measured with ordinary likelihood curvature.
    p=len(b)
    if raw:
        blocks=riskset(a,d+1,rank=False)
    else:
        blocks=riskset(a,d,rank=True)
    total=blocks[0][0].shape[1]
    ll,u,I=efron(blocks,np.r_[b,np.zeros(total-p)],np.zeros(total))
    D=np.linalg.solve(I[:p,:p],I[:p,p:])
    r=u[p:]-D.T@u[:p];v=I[p:,p:]-D.T@I[:p,p:]
    assert np.linalg.eigvalsh(v).min()>1.e-9
    names={terms[d]+'_log_time':[0]} if raw else dict(global_test=list(range(len(terms))),stage_block=[4,5,6],**{name:[j] for j,name in enumerate(terms)})
    for k,j in names.items():
        stat=r[j]@np.linalg.solve(v[np.ix_(j,j)],r[j])
        records.append(dict(**tag,term=k,df=len(j),chisquare=stat,p=chi2.sf(stat,len(j))))
def compare(a,d,tag,b,pen,blocks,kind=0):
    n=len(a);p=len(b);counts=np.ones((1,n),dtype=np.int32)
    r=solve(a,counts,d,kind=kind,ridge=int(pen[-1]))[0]
    assert r[0]==0
    compiled=r[4:4+p];ll,grad,info=efron(blocks,compiled,pen)
    if not kind and pen[-1]:
        prior=np.load(CACHE/(tag['cohort']+'_'+str(tag['AI_included'])+'_full.npy'))
        assert np.allclose(r,prior,rtol=0,atol=1.e-12)
    # Central differences on a non-optimal vector verify the penalty sign as well as data gradients.
    x=compiled+np.linspace(-.039,.042,p)
    _,ga,ha=efron(blocks,x,pen)
    forward=[efron(blocks,x+delta,pen) for delta in np.eye(p)*1.e-5]
    backward=[efron(blocks,x-delta,pen) for delta in np.eye(p)*1.e-5]
    num=np.array([(f[0]-s[0])/2.e-5 for f,s in zip(forward,backward)])
    numH=np.column_stack([(s[1]-f[1])/2.e-5 for f,s in zip(forward,backward)])
    errs=dict(max_log_coef_error=max(abs(compiled-b)),objective_error=abs(ll-r[2]),max_score_error=max(abs(grad-r[4+p:4+2*p])),max_info_error=abs(info-r[4+2*p:].reshape(p,p)).max(),gradient_FD_error=max(abs(ga-num)),hessian_FD_error=abs(ha-numH).max())
    assert max(errs.values())<1.e-6,errs
    return dict(**tag,**errs)
def main():
    diag=[];tests=[];checks=[];split=[];replicas=[]
    gen=np.random.Generator(np.random.PCG64(25122607))
    for cohort,x in data().items():
        d=1 if cohort=='colon' else 2
        sampled={}
        for j in range(1,B+1):
            idx=gen.integers(0,len(x),size=len(x),dtype=np.int64)
            if j in (1,5000,10000):sampled[j]=idx
        for ai in [0,1]:
            a,terms=design(x,cohort,ai)
            tag=dict(cohort=cohort,AI_included=ai)
            # Check the first, middle and last draws with duplicate patients literally expanded.
            original=np.load(CACHE/f'{cohort}_{ai}_boot.npy')
            for j,idx in sampled.items():
                out=dict(**tag,draw=j,status=int(original[j,0]))
                if out['status']==0:
                    b,_,_=refit(a[idx],d,1)
                    out['max_log_coef_error']=np.max(abs(original[j,4:]-b))
                    assert out['max_log_coef_error']<1.e-6
                replicas.append(out)
            for label,r,q in [('constant',0,0),('continuous',d,1),('continuous_unpenalized',d,0)]:
                b,pen,blocks=refit(a,r,q)
                row=dict(**tag,form=label)
                checks.append(compare(a,r,row,b,pen,blocks))
                score(a,terms,b,r,row,diag)
                if ai and ((d==1 and label=='constant') or (d==2 and label=='continuous')):
                    null=refit(a,d-1,1)[0] if d>1 else b
                    score(a,terms,null,d-1,tag,tests,raw=True)
            b,pen,blocks=refit(a,1,0,'split')
            row=dict(**tag,form='posthoc_730_5')
            checks.append(compare(a,1,row,b,pen,blocks,1))
            info=efron(blocks,b,pen)[2];cov=np.linalg.inv(info)
            for name,ii in [('early',[0]),('late',[0,len(b)-1]),('late_vs_early',[len(b)-1])]:
                value=b[ii].sum();se=np.sqrt(cov[np.ix_(ii,ii)].sum())
                split.append(dict(**tag,stromal=name,beta=value,HR=np.exp(value),lo=np.exp(value-1.959964*se),hi=np.exp(value+1.959964*se)))
    t=pd.DataFrame(tests).sort_values('p')
    t['p_Holm']=np.minimum(1,np.maximum.accumulate(t.p.values*np.array([2,1])))
    save(t,'time_tests.csv');save(diag,'diagnostics.csv')
    save(checks,'verification.csv');save(split,'split_sensitivity.csv')
    save(replicas,'replicate_checks.csv')
    print('Holm-adjusted tests\n',t.to_string(index=False))
    print('Verification',pd.DataFrame(checks).iloc[:,3:].max())
    d=pd.DataFrame(diag)
    print(d.loc[(d.AI_included==1)&(d.term.isin(['global_test','stromal','epithelial'])|(d.p<.05))].to_string(index=False))
if __name__=='__main__':main()
