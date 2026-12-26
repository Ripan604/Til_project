"""Internal validation of two-year mortality. All four models include stromal grade.
Python 3.10, g++-14, from the project root after paired/manual.py.
No patient-level exports. Confidence ranges repeat model fitting.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import subprocess,io
import pandas as pd
import numpy as np
from scipy.special import expit,logit
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score
from lifelines import KaplanMeierFitter,CoxPHFitter
base=Path(__file__).resolve().parent
out=base/'results'
out.mkdir(exist_ok=True)
B=1000
TH=np.arange(5,31)/100
NAMES=['base','AI','epithelial','both']
comparisons=[(1,0),(2,0),(3,0),(3,2)]
exe=base/('risk.exe' if os.name=='nt' else 'risk')
def data(expanded):
    d=pd.read_csv(base.parent/'paired/cache/manual_paired.csv')
    d=d[d.OS_days.gt(0)].dropna(subset=['stage','OS','age','sex','TIL_pct','TIL_grade','stromal_grade']).copy()
    d['msih']=d.MSI.map({'MSS':0,'MSI-H':1,'MSI-H/POLE':1})
    if expanded:d=d.dropna(subset=['msih','differentiation'])
    d=d.sort_values(['OS_days','patient_id'],ascending=[False,True]).reset_index(drop=True)
    n=len(d)
    assert n==(340 if expanded else 366) and d.patient_id.is_unique
    stage=d.stage.map({'I':1,'II':2,'III':3,'IV':4})
    X=np.column_stack([(d.age-65)/10,d.sex.eq("MALE"),*(stage.eq(i) for i in [2,3,4]),
                       d.stromal_grade,d.msih.fillna(0),d.differentiation.fillna(0)-2,d.TIL_pct/10,d.TIL_grade])
    days=np.minimum(d.OS_days.to_numpy(int),731)
    y=(d.OS.eq(1)&d.OS_days.le(730.5)).to_numpy(int)
    folds=np.zeros((n,10),int)
    for f,(train,test) in enumerate(RepeatedStratifiedKFold(n_splits=5,n_repeats=10,random_state=73051).split(X,y)):
        folds[test,f//5]=f%5
    z=np.column_stack([days,y,stage,X,folds])
    assert np.isfinite(z).all()
    f=io.StringIO()
    print(n,B,5,int(not expanded),8497+int(expanded),file=f)
    np.savetxt(f,z,fmt=['%d']*3+['%.17g']*10+['%d']*10)
    r=subprocess.run([str(exe)],input=f.getvalue(),capture_output=True,check=True,text=True)
    res=np.fromstring(r.stdout,sep=' ').reshape(B+1,5,n)
    assert (res[:,0].sum(axis=1)==n).all()
    # Verify the two key point estimates against a separate implementation.
    for k in (2,3):
        cols=list(range(8 if expanded else 6))+([8] if k==3 else [])+[9]
        v=pd.DataFrame(X[:,cols])
        v.columns=['x'+str(j) for j in cols]
        pred=np.zeros(n)
        for fold in folds.T:
            for j in range(5):
                a=v.loc[fold!=j].copy()
                penalty=1/(len(a)*a.var().to_numpy())
                a['event']=y[fold!=j];a['time']=days[fold!=j]
                c=CoxPHFitter(penalizer=penalty).fit(a,'time','event',fit_options={'precision':1e-11})
                # Evaluate at day 730 without interpolation at a censoring time.
                h=c.baseline_cumulative_hazard_.loc[:730].iloc[-1,0]
                pred[fold==j]+=-np.expm1(-h*c.predict_partial_hazard(v.loc[fold==j]).values)/10
        err=abs(pred-res[0,k+1]).max()
        print('lifelines validation',n,NAMES[k],err,flush=True)
        assert err<.00005
    return days,y,res
def ipcw(days,y,w):
    # Equal-day ordering: deaths before censorings. Weighted products allow
    # copies of bootstrap participants to appear with their true frequency.
    total=np.bincount(days,weights=w,minlength=732)
    events=np.bincount(days,weights=w*y,minlength=732)
    risk=np.cumsum(total[::-1])[::-1]
    gc=(total-events)/np.maximum(risk-events,1)
    gminus=np.r_[1,np.cumprod(1-gc[:-1])]
    assert gminus[-1]>0
    v=w*(y+(days==731))/gminus[days]
    assert abs(v.sum()-len(w))<1e-6
    return v,gminus[-1]
def fit_slope(p,y,v):
    x=np.stack([np.ones(len(p)),logit(np.clip(p,1e-8,1-1e-8))],axis=1)
    b=np.array([0.,1.])
    for _ in range(40):
        m=expit(x@b)
        step=np.linalg.solve(x.T@((v*m*(1-m))[:,None]*x),x.T@(v*(y-m)))
        b+=step
        if abs(step).max()<1e-8:return b[1]
    raise RuntimeError('calibration slope failed')
def assess(expanded):
    t,y,raw=data(expanded)
    n=len(t); model='extended' if expanded else 'core'
    est=[];nb=[];cal=[]
    strata=np.array_split(np.arange(n),4)
    for rep,r in enumerate(raw):
        w=r[0];v,g=ipcw(t,y,w)
        observed=v@y/n
        netall=observed-(1-observed)*TH/(1-TH)
        scores=[];benefit=[]
        if rep==0:
            km=KaplanMeierFitter().fit(t,y)
            assert abs(1-km.predict(730)-observed)<1e-10
            print(model,'n',n,'deaths',y.sum(),'at risk',sum(t==731),'censored',sum((t<731)&(y==0)),'G',g,'observed',observed,flush=True)
            null=observed*(1-observed)
        for k,p in enumerate(r[1:]):
            auc=roc_auc_score(y,p,sample_weight=v)
            brier=(v@(y-p)**2)/n
            slope=fit_slope(p,y,v)
            scores.append([w@p/n,observed,auc,brier,slope])
            action=(p[:,None]>=TH)
            nb0=(v*y)@action/n-((v*(1-y))@action/n)*TH/(1-TH)
            benefit.append(nb0)
            if rep==0:
                order=np.argsort(p)
                for j,ids in enumerate(strata):
                    u=order[ids];fit=KaplanMeierFitter().fit(t[u],y[u])
                    lo,hi=fit.confidence_interval_.loc[:730].iloc[-1]
                    cal.append([model,NAMES[k],j+1,len(u),int(y[u].sum()),p[u].mean(),1-fit.predict(730),1-hi,1-lo])
        est.append(scores); nb.append(benefit)
    met=['predicted','observed','AUC','Brier','slope']
    est=np.array(est);nb=np.array(nb)
    assert np.isfinite(est).all() and np.isfinite(nb).all()
    def stats(a):
        return np.column_stack([a[0],np.quantile(a[1:],[.025,.975],axis=0).T])
    perf=[];net=[]
    for i,j in [(k,None) for k in range(4)]+comparisons:
        key=NAMES[i] if j==None else NAMES[i]+' minus '+NAMES[j]
        a=est[:,i] if j==None else est[:,i]-est[:,j]
        b=nb[:,i] if j==None else nb[:,i]-nb[:,j]
        for m,v in zip(met,stats(a)):
            perf.append([model,key,m,*v])
        for threshold,v in zip(TH,stats(b)):
            net.append([model,key,threshold,*v])
    ob=est[:,0,1]
    allnet=ob[:,None]-(1-ob[:,None])*TH/(1-TH)
    for threshold,vs in zip(TH,stats(allnet)):
        net.append([model,'all',threshold,*vs])
        net.append([model,'none',threshold,0,0,0])
    return perf,net,cal
if __name__=='__main__':
    subprocess.run(['g++','-std=c++17','-fopenmp','-O3',str(base/'risk.cpp'),'-o',str(exe)],check=True)
    a,b,c=assess(False)
    p,q,r=assess(True)
    s=pd.DataFrame(a+p,columns=['cohort','model','metric','value','lo','hi'])
    s.to_csv(out/'performance.csv',index=False)
    pd.DataFrame(b+q,columns=['cohort','model','threshold','nb','lo','hi']).to_csv(out/'decisions.csv',index=False)
    pd.DataFrame(c+r,columns=['cohort','model','quartile','n','deaths','predicted','km_risk','lo','hi']).to_csv(out/'calibration.csv',index=False)
    print(s[s.model.isin(['both','epithelial','both minus epithelial'])].to_string(index=False))

