"""Reproduce exploratory matched contrasts on the frozen participant series."""
from sources import *
from scipy.stats import rankdata,mannwhitneyu,spearmanr
import numpy as np
sys.path.insert(0,str(BASE/'extension/rna'))
import molecular
E,S,X='TIL_grade','stromal_grade','TIL_pct'
B=10000
def std(x):
    x=x-x.mean(axis=1,keepdims=True)
    return x/np.linalg.norm(x,axis=1,keepdims=True)
def ranks(a):return std(rankdata(a,method='average',axis=1))
def delta(a):
    r=ranks(a)
    return ((r[:,:,1:2]-r[:,:,:1])*r[:,:,2:]).sum(1)
def boot(a,fun,seed):
    rng=np.random.default_rng(seed);n=len(a)
    v=np.vstack([fun(a[None])]+[fun(a[rng.integers(0,n,size=(100,n))]) for _ in range(B//100)])
    assert len(v)==B+1 and np.isfinite(v).all()
    return v
def holm(p,m=None):
    p=np.asarray(p);idx=p.argsort()
    adj=np.minimum(1,np.maximum.accumulate(p[idx]*((m or len(p))-np.arange(len(p)))))
    return adj[idx.argsort()]
def stats(draws,null=0):
    obs=draws[0];d=draws[1:]-obs
    lo,hi=np.percentile(draws[1:],[2.5,97.5],axis=0)
    p=(1+(abs(d)>=abs(obs-null)-1e-14).sum(axis=0))/(B+1)
    return dict(estimate=obs,lo=lo,hi=hi,p=p)
def save(name,df):
    df.to_csv(OUT/(name+'.csv'),index=False)
    print(name,df.round(5).to_string(index=False),flush=True)
def compare():
    d=clinical()
    g=molecular.expression().groupby('patient_id',sort=True).mean()
    genes=list(molecular.KEYS)
    a=d.join(g,how='inner',validate='one_to_one')[[E,S,X]+genes].to_numpy(float)
    assert a.shape==(391,8)
    v=boot(a,delta,25122604)
    for i in range(6):
        check=spearmanr(a[:,1],a[:,i+2]).statistic-spearmanr(a[:,0],a[:,i+2]).statistic
        assert abs(check-v[0,i])<1.e-12
    frame=pd.DataFrame(dict(marker=genes,n=len(a),D_AI=v[0,0],D_gene=v[0,1:],**stats(v[:,0:1]-v[:,1:])))
    frame['holm']=holm(frame.p)
    save('rna_gap',frame)
    q=pd.read_csv(BASE/'replication/cache/overlap.csv').sort_values('patient_id').set_index('patient_id')
    assert len(q)==324 and np.allclose(d.loc[q.index,[E,S,X]],q[[E,S,X]])
    arr=q[[E,S,X,'regional','restricted','sTIL']].to_numpy(float)
    v=boot(arr,delta,25122601)
    gaps=v[:,1:]-v[:,:1]
    frame=pd.DataFrame(dict(measure=['whole tissue','tumour restricted','stromal density'],n=len(q),D_AI=v[0,0],D_alt=v[0,1:],**stats(gaps)))
    frame['holm']=holm(frame.p,4)
    cent=gaps[1:]-gaps[0]
    frame['lower_test']=(1+(cent>=gaps[0]+.05).sum(0))/(B+1)
    frame['upper_test']=(1+(cent<=gaps[0]-.05).sum(0))/(B+1)
    frame['equiv_p']=frame[['lower_test','upper_test']].max(axis=1)
    frame['equiv_holm']=holm(frame.equiv_p,4)
    save('alternate_gap',frame)
def human():
    d=clinical()
    attr=[];r={}
    for k in books:
        s=read(k)
        assert s.key.str.fullmatch('TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}'+('-01' if k=='TSR22' else '')).all()
        s.index=s.key.str[:12]
        assert s.index.is_unique and not s.value.isna().any()
        z=d.join(s.value,how='inner',validate='one_to_one')
        attr.append(dict(source=k,available=len(s),eligible=len(d),matched=len(z),unmatched=len(d)-len(z),source_only=len(s)-len(z)))
        r[k]=z
    save('human_linkage',pd.DataFrame(attr))
    z=r['Wu']
    assert set(z.value)=={'desert','excluded','inflamed'}
    data={k:z.loc[z.value==k,[X,S,E]].to_numpy(float) for k in ['desert','excluded','inflamed']}
    rows=[]
    for key,t in data.items():
        for j,var in enumerate([X,S,E]):
            a,b,c=np.percentile(t[:,j],[25,50,75])
            rows.append(dict(phenotype=key,n=len(t),variable=var,q1=a,median=b,q3=c))
    save('phenotypes',pd.DataFrame(rows))
    def probability(a,b):
        n=a.shape[1];m=b.shape[1]
        ranks=rankdata(np.concatenate((a,b),axis=1),axis=1)
        return (ranks[:,:n].sum(1)-n*(n+1)/2)/(m*n)
    def calc(u):
        i,e,h=[u[k] for k in ['inflamed','excluded','desert']]
        return np.column_stack((probability(i,e),probability(e,h)[:,0],probability(i,h)[:,0]))
    if min(map(len,data.values()))>=5:
        rng=np.random.default_rng(25122601)
        v=np.vstack([calc({k:a[None] for k,a in data.items()})]+[calc({k:a[rng.integers(0,len(a),(100,len(a)))] for k,a in data.items()}) for _ in range(B//100)])
        frame=pd.DataFrame(dict(group1=['inflamed']*3+['excluded','inflamed'],group2=['excluded']*3+['desert']*2,measure=[X,S,E,X,X],**stats(v,.5)))
        frame['holm']=holm(frame.p)
        for idx,row in frame.iterrows():
            x,y=[data[k][:,[X,S,E].index(row.measure)] for k in (row.group1,row.group2)]
            assert abs(mannwhitneyu(x,y).statistic/(len(x)*len(y))-row.estimate)<1e-12
        save('phenotype_pairs',frame)
    j=pd.concat([r['TSR22'].value,r['TSR21'].value],axis=1,join='inner')
    same=int((j.iloc[:,0]==j.iloc[:,1]).sum())
    save('tsr_overlap',pd.DataFrame([dict(both=len(j),equal=same,differ=len(j)-same)]))
    def adj(a):
        v=ranks(a);y=v[:,:,:3];t=v[:,:,3:]
        cor=(y*t).sum(1,keepdims=True)
        res=std(y-t*cor)
        D=((y[:,:,1]-y[:,:,0])*y[:,:,2]).sum(1)
        A=((res[:,:,1]-res[:,:,0])*res[:,:,2]).sum(1)
        return np.column_stack([cor[:,0,2],D,A,A-D])
    out=[]
    for k in ['TSR22','TSR21']:
        a=r[k][[E,S,X,'value']].to_numpy(float)
        assert np.isin(a[:,3],np.arange(0,101,10)).all()
        out.append(pd.DataFrame(dict(source=k,n=len(a),measure=['rho_area','unadjusted','adjusted','change'],**stats(boot(a,adj,25122601)))))
    df=pd.concat(out,ignore_index=True)
    df.loc[~df.measure.isin(['rho_area','change']),'p']=np.nan
    df.loc[df.p.notna(),'holm']=holm(df.p.dropna())
    save('tsr',df)
if __name__=='__main__':human();compare()
