"""Continuous grade effects: C++ Efron model and paired patient refits."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np,pandas as pd,sys,subprocess,time,json,hashlib
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
CACHE=HERE/'cache';CACHE.mkdir(exist_ok=True)
OUT=HERE/'results';OUT.mkdir(exist_ok=True)
EXE=CACHE/('efron.exe' if os.name=='nt' else 'efron')
DATA=ROOT/'paired/cache/manual_paired.csv'
B=10000
def data():
    raw=DATA.read_bytes()
    if hashlib.sha256(raw).hexdigest()!='3549b74a83b49c86ab6497455a297e27f50446defef312e85efd8b2494f55a1f':
        raise ValueError('Frozen input differs. Check paired data version, file encoding and ordering.')
    df=pd.read_csv(DATA)
    assert df.patient_id.nunique()==len(df)==392 and df.site.eq('COAD').all()
    x=df[df.OS_days.gt(0)].dropna(subset=['OS','age','stage','sex','TIL_pct','TIL_grade','stromal_grade']).copy()
    assert x.stage.isin(['I','II','III','IV']).all() and x.sex.isin(['FEMALE','MALE']).all()
    x['stromal']=x.stromal_grade;x['epithelial']=x.TIL_grade
    x['age10']=(x.age-65)/10;x['AI10']=x.TIL_pct/10;x['male']=x.sex.eq('MALE').astype(int)
    for s in ['II','III','IV']:x['stage_'+s]=x.stage.eq(s).astype(int)
    x['stratum']=0
    y=x.copy()
    y['stratum']=y.MSI.map({'MSS':0,'MSI-H':1,'MSI-H/POLE':1})
    y=y.dropna(subset=['stratum','differentiation']).copy()
    assert len(x)==366 and x.OS.sum()==79 and len(y)==340 and y.OS.sum()==74
    return {'colon':x,'MSI':y}
def design(frame,cohort,AI):
    names=['stromal','epithelial','age10','male','stage_II','stage_III','stage_IV']
    if cohort=='MSI':names+=['differentiation']
    if AI:names+=['AI10']
    a=np.ascontiguousarray(frame[['OS_days','OS','stratum']+names].to_numpy(),dtype='<f8')
    assert np.isfinite(a).all()
    return a,names
def solve(a,counts,d,kind=0,ridge=1):
    n,k=a.shape;k-=3
    h=np.array([n,k,d,kind,ridge,len(counts)],dtype='<i4')
    buf=h.tobytes()+a.tobytes()+counts.astype('<i4',copy=False).tobytes()
    res=subprocess.run([str(EXE)],input=buf,stdout=subprocess.PIPE,check=True)
    z=np.frombuffer(res.stdout,dtype='<f8').reshape(len(counts),-1)
    p=k+d;assert z.shape[1]==4+2*p+p*p
    return z
def save(table,name):
    pd.DataFrame(table).to_csv(OUT/name,index=False,float_format='%.13g')
def main():
    start=time.monotonic()
    subprocess.run(['g++','-Wall','-O3','-std=c++17','-fopenmp',str(HERE/'efron.cpp'),'-o',str(EXE)],check=True)
    rng=np.random.Generator(np.random.PCG64(25122607))
    coefs=[]; bands=[]; qc=[]; provenance=[]
    for c,frame in data().items():
        d=1 if c=='colon' else 2
        n=len(frame)
        counts=np.zeros((B+1,n),dtype=np.int32);counts[0]=1
        for b in range(1,B+1):counts[b]=np.bincount(rng.integers(0,n,size=n,dtype=np.int64),minlength=n)
        fits=[]
        for ai in (0,1):
            a,names=design(frame,c,ai)
            p=len(names)+d
            tag={'cohort':c,'AI_included':ai,'n':n,'deaths':int(frame.OS.sum())}
            provenance.append(dict(**tag,sha256_design=hashlib.sha256(a.tobytes()).hexdigest(),sha256_bootstrap_counts=hashlib.sha256(counts.tobytes()).hexdigest()))
            zz=[]
            for startrow in range(0,B+1,500):
                z=solve(a,counts[startrow:startrow+500],d)
                zz.append(z[:,:p+4].copy())
                if not startrow:np.save(CACHE/f'{c}_{ai}_full.npy',z[0])
                if startrow%2000==0:print(c,ai,startrow,np.bincount(z[:,0].astype(int)),round(time.monotonic()-start,2),flush=True)
            f=np.vstack(zz);assert f[0,0]==0
            np.save(CACHE/f'{c}_{ai}_boot.npy',f)
            fits.append((tag,names+['stromal_log_time','epithelial_log_time'][:d],f))
        keep=(fits[0][2][:,0]==0)&(fits[1][2][:,0]==0);keep[0]=False
        event=a[a[:,1]==1,0]
        l,u=np.quantile(event,[.05,.95])
        grid=np.unique(np.r_[np.linspace(l,u,151),[x*365.25 for x in (.5,1,2,3,5) if l<=x*365.25<=u]])
        for tag,names,f in fits:
            qc.append(dict(**tag,n_refit=B,paired_valid=int(keep.sum()),n_singular=int((f[:,0]==1).sum()),n_linesearch=int((f[:,0]==2).sum()),n_maxit=int((f[:,0]==3).sum()),max_score=float(f[keep,3].max()),max_iterations=int(f[keep,1].max()),ll_penalized=f[0,2]))
            for j,term in enumerate(names):
                beta=f[0,4+j];lo,hi=np.quantile(f[keep,4+j],[.025,.975])
                coefs.append(dict(**tag,term=term,beta=beta,lo=lo,hi=hi,HR=np.exp(beta),HR_lo=np.exp(lo),HR_hi=np.exp(hi)))
            for j in range(d):
                for t in grid:
                    g=np.log((t+30)/395.25)
                    v=f[:,4+j]+g*f[:,len(names)+4-d+j]
                    lo,hi=np.quantile(v[keep],[.025,.975])
                    bands.append(dict(**tag,term=names[j],day=t,at_risk=int((a[:,0]>=t).sum()),beta=v[0],lo=lo,hi=hi))
        save(coefs,'coefficients.csv');save(bands,'bands.csv');save(qc,'refits.csv');save(provenance,'inputs.csv')
    print('Total wall seconds',round(time.monotonic()-start,2))
if __name__=='__main__':main()
