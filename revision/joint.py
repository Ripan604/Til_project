"""Run in research/ with the private input tree. No patient rows written."""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd
from scipy.stats import rankdata,spearmanr,norm
O=Path(__file__).resolve().parent
def rhos(a):
    y=rankdata(a,axis=1,method='average')
    y-=y.mean(1,keepdims=True)
    y/=np.sqrt((y*y).sum(axis=1,keepdims=True))
    s,e=(y[:,:,:2].transpose(0,2,1)@y[:,:,2:]).transpose(1,0,2)
    return np.stack([s,e,s-e],axis=2)
def compute(x,seed):
    rng=np.random.default_rng(seed)
    y=np.concatenate([rhos(x[None])]+[rhos(x[rng.integers(len(x),size=(100,len(x)))]) for _ in range(100)])
    assert np.isfinite(y).all()
    for j in range(x.shape[1]-2):
        for i in range(2):assert abs(spearmanr(x[:,2+j],x[:,i])[0]-y[0,j,i])<1e-12
    return y
def pack(name,x,seed,terms):
    p=np.percentile(x[1:],[2.5,97.5],axis=0)
    return [dict(series=name,metric=t,value=x[0,i],lo=p[0,i],hi=p[1,i],seed=seed,valid=len(x)-1) for i,t in enumerate(terms)]
def holm(u,m):
    x=np.r_[u,np.ones(m-len(u))];i=np.argsort(x)
    return np.minimum(1,np.maximum.accumulate((m-np.arange(m))*x[i]))[np.argsort(i)][:len(u)]
def main():
    d=pd.read_csv('paired/cache/manual_paired.csv').sort_values('patient_id').set_index('patient_id',verify_integrity=True)
    a=pd.read_excel('prognosis/cache/til.xlsx').query('Study in ["COAD","READ"]').set_index('ParticipantBarcode',verify_integrity=True)
    g=pd.read_excel('paired/cache/grasso.xlsx',sheet_name='Table S12- Path. assessment',header=5).set_index('CASE ID',verify_integrity=True).iloc[:,4:6].dropna()
    c=pd.read_excel('prognosis/cache/cdr.xlsx').query('type in ["COAD","READ"]').set_index('bcr_patient_barcode',verify_integrity=True)
    idx=a.index.intersection(c.index);assert a.loc[idx].Study.eq(c.loc[idx].type).all()
    assert len(idx)==555 and a.Slide.is_unique and (a.Slide.str[:12]==a.index).all()
    assert idx.intersection(g.index).sort_values().equals(d.index)
    print('S12 graded by Saltz / CDR availability',pd.crosstab(g.index.isin(a.index),g.index.isin(c.index)).values)
    print('S12 in clinical by site with Saltz and without',c.loc[c.index.intersection(g.index)].groupby('type').size().to_dict(),c.loc[c.index.intersection(g.index.difference(a.index))].groupby('type').size().to_dict())
    keys=['stromal_grade','TIL_grade','TIL_pct']
    x=d[keys].to_numpy(float)
    seed=20261274
    y=compute(x,seed);terms=['rhoS','rhoE','gap']
    out=pack('Primary',y[:,0],seed,terms)
    out+=pack('Human',compute(x[:,[0,1,1]],seed)[:,0,:1],seed,['rhoSE'])
    mat=pd.crosstab(d.TIL_grade,d.stromal_grade)
    mat.to_csv(O/'grades.csv')
    for k in range(2):
        counts=np.bincount(x[:,k].astype(int));num=int((counts*(counts-1)).sum()//2)
        out.append(dict(series='Ties',metric=keys[k],value=num/(392*391/2),numerator=num,denominator=392*391//2))
    m=pd.read_excel('replication/cache/tcga_metadata.xlsx').set_index('caseid',verify_integrity=True)
    q=d.join(m[['tissue','lymph','tumor','til','sTIL']],how='inner',validate='one_to_one');assert len(q)==324
    q['whole']=q.lymph/q.tissue*100;q['tum']=q.til/q.tumor*100
    arr=q[keys+['whole','tum','sTIL']].to_numpy(float)
    seed=25122601
    v=compute(arr,seed);delta=v-v[:,:1]
    for i,k in enumerate(['Saltz','Zhang whole','Zhang tumour','Zhang density']):
        out+=pack(k,v[:,i],seed,terms)
        if i:out+=pack(k,delta[:,i],seed,['dS','dE','dGap'])
    out+=pack('Zhang tumour vs whole',v[:,2]-v[:,1],seed,['dS','dE','dGap'])
    x=delta[:,1:,2];b=x[1:]-x[0]
    p=(1+(abs(b)>=abs(x[0])-1e-14).sum(0))/len(x)
    lt=(1+(b>=x[0]+.05).sum(0))/len(x);ut=(1+(b<=x[0]-.05).sum(0))/len(x)
    eq=np.maximum(lt,ut)
    ref=pd.read_csv('upgrade/results/alternate_gap.csv')
    np.testing.assert_allclose(np.c_[x[0],p,holm(p,4),lt,ut,eq,holm(eq,4)],ref[['estimate','p','holm','lower_test','upper_test','equiv_p','equiv_holm']],atol=1e-12)
    pd.DataFrame(out).to_csv(O/'components.csv',index=False)
    s=np.std(y[1:,0,2],ddof=1)*np.sqrt(len(d))
    pd.DataFrame([dict(target=h,variance_multiplier=f,sd_scaled=s,complete=(n:=int(np.ceil((norm.ppf(.975)*s/h)**2*f))),screen=int(np.ceil(n/.85))) for f in [1,1.5] for h in [.04,.05,.06]]).to_csv(O/'precision.csv',index=False)
    sys.path.insert(0,str(Path('upgrade/structure').resolve()));import latent
    mat=latent.targets(latent.source(),np.ones((1,391)))[2][0]
    rr=[]
    for relS,relE in [(1,1),(.9,.9),(.85,1),(1,.85)]:
        for j,gene in enumerate(latent.NAMES[:5]):
            # Unit grade and marker variances, independent additive errors.
            # Maximise both marker reliabilities subject to proposed ratio.
            M=mat[np.ix_([5,j,7,6],[5,j,7,6])]
            u,v=M[:2,2:]@np.array([relS**-.5,-relE**-.5])
            t=(v/u)**2 if u*v>0 else np.nan
            def psd(x,g):
                N=M.copy();np.fill_diagonal(N,[x,g,relS,relE])
                return np.linalg.eigvalsh(N).min()
            minEig=psd(min(1,1/t),min(1,t)) if t>0 else np.nan
            rr.append(dict(marker=gene,RS=relS,RE=relE,ai=u,gene=v,ratio=t,minimum_eigenvalue=minEig,admissible=bool(minEig>=-1e-10),basis_min=psd(1,1)))
    pd.DataFrame(rr).to_csv(O/'threshold.csv',index=False)
if __name__=='__main__':main()
