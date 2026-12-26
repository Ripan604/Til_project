"""Read-only check against the original source releases. No row-level output.

Run with Python 3.10 in the research environment at the project root.
Requires previous source caches. No cached project functions or executables called.
Primary target: inputs and statistics already reported. No alternative endpoint.
"""
from pathlib import Path
import os, warnings, json
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import pandas as pd
import numpy as np
from scipy.special import expit,logit
from scipy.optimize import minimize,root
from scipy.stats import spearmanr,rankdata,kendalltau
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
warnings.filterwarnings('ignore',category=UserWarning,module='openpyxl')
B=Path.cwd()
if not __debug__:raise ValueError('Run with assertions enabled')
raw=pd.read_excel(B/'prognosis/cache/til.xlsx')
raw=raw[raw.Study.isin(['READ','COAD'])].set_index('ParticipantBarcode',verify_integrity=True)
clinical=pd.read_excel(B/'prognosis/cache/cdr.xlsx')
clinical=clinical[clinical.type.isin(['READ','COAD'])].set_index('bcr_patient_barcode',verify_integrity=True)
book=pd.ExcelFile(B/'paired/cache/grasso.xlsx')
s12=book.parse('Table S12- Path. assessment',header=5).set_index('CASE ID',verify_integrity=True)
gr=s12.iloc[:,3:6].copy()
assert 'differentiation' in gr.columns[0] and '(TIL)' in gr.columns[1] and 'stroma' in gr.columns[2]
gr.columns=['diff','E','S']
assert len(gr)==595 and (gr.E.isna()==gr.S.isna()).all()
gr=gr.dropna(subset=['E','S'])
assert len(gr)==425
assert set(gr.E)==set(gr.S)==set(range(4))
s1=book.parse(0,header=2).set_index('Sample',verify_integrity=True)
s23=book.parse('Table S23- Excluded samples',header=2).set_index('Sample',verify_integrity=True)
assert len(gr.index.intersection(s1.index))==404 and len(gr.index.intersection(s23.index))==21
m=raw[['Study','til_percentage','Slide']].join(clinical,how='inner')
assert len(raw)==556 and len(m)==555 and (m.Study==m.type).all() and m.Redaction.isna().all()
assert (m.Slide.str[:12]==m.index).all()
d=m.join(gr,how='inner').join(s1[['MsiStatus']]).sort_index()
assert len(d)==392 and (d.type=='COAD').all()
assert len(d.index.intersection(s23.index))==17
d['age']=d.age_at_initial_pathologic_diagnosis
d['stage']=d.ajcc_pathologic_tumor_stage.str.extract(r'^Stage (I{1,3}|IV)[ABC]?$',expand=False)
d['days']=pd.to_numeric(d['OS.time'],errors='coerce')
d['event']=pd.to_numeric(d.OS,errors='coerce')
d['m']=d.MsiStatus.map({'MSS':0,'MSI-H':1,'MSI-H/POLE':1})
d['sex']=d.gender.eq('MALE').astype(int)
paired=pd.read_csv('paired/cache/manual_paired.csv').set_index('patient_id').sort_index()
assert d.index.equals(paired.index)
for i,j in [('E','TIL_grade'),('S','stromal_grade'),('diff','differentiation'),('til_percentage','TIL_pct'),('age','age'),('event','OS'),('days','OS_days')]:
    np.testing.assert_allclose(d[i],paired[j],equal_nan=True)
for i,j in [('MsiStatus','MSI'),('gender','sex'),('stage','stage')]:
    assert d[i].fillna('missing').equals(paired[j].fillna('missing')),i
print('Source rebuild 556 -> 555 -> 414 COAD -> 392 paired. Every grade, score, stage, MSI, differentiation, age, sex, OS and time agrees.')
print('Paired in S1 and S23:',len(d.index.intersection(s1.index)),len(d.index.intersection(s23.index)))
print('S23 reasons:',dict(s23.loc[d.index.intersection(s23.index)].Reason.value_counts()))
def gap(frame,key='til_percentage'):
    return spearmanr(frame.S,frame[key]).statistic-spearmanr(frame.E,frame[key]).statistic
def boot(frame,seed):
    # Chunked paired resampling using independent Pearson moments on reranked rows.
    stream=np.random.Generator(np.random.PCG64(seed));arr=frame[['S','E','til_percentage']].to_numpy(float)
    draws=[]
    for _ in range(100):
        z=arr[stream.integers(len(arr),size=(100,len(arr)))]
        q=rankdata(z,axis=1)
        q-=(len(frame)+1)/2
        cross=(q[:,:,:2]*q[:,:,2:]).sum(1)
        ss=(q*q).sum(1)
        c=cross/np.sqrt(ss[:,:2]*ss[:,2:])
        draws.extend(c[:,0]-c[:,1])
    return np.r_[gap(frame),np.quantile(draws,[.025,.975])]
baseline=boot(d,20261274)
print('Primary d,rho CI',baseline)
np.testing.assert_allclose(baseline,list(json.loads(Path('paired/results/manual_summary.json').read_text())['stromal_minus_epithelial_rho'].values()),atol=1e-10)
only=d.loc[d.index.isin(s1.index)]
subset=boot(only,22886)
print('S1 sensitivity',len(only),subset)
record=pd.read_csv('grading/results/recoding.csv').query('sample=="paired_in_S1" and term=="st_minus_ep" and scheme=="four_codes"')
np.testing.assert_allclose(subset,record[['estimate','low','high']].values[0],atol=1e-10)
assert pd.crosstab(d.E,d.S).to_numpy().tolist()==[[46,190,17,0],[2,38,57,2],[0,3,28,2],[0,0,4,3]]
for name in ['E','S']:
    y=d[name];x=d.til_percentage
    obs=[spearmanr(x,y).statistic,kendalltau(x,y).statistic,roc_auc_score(y>=2,x)]
    print(name,'rho, tau_b, binary AUC',obs)
    np.testing.assert_allclose(obs,[.279,.219,.673] if name=='E' else [.426,.339,.722],atol=5e-4)
delta=gap(d[d.m==1])-gap(d[d.m==0])
assert abs(delta-(-.29798251492912253))<1e-10
print('MSI difference',delta)
alt=pd.read_excel('replication/cache/tcga_metadata.xlsx').set_index('caseid',verify_integrity=True)
joint=d.join(alt[['tissue','lymph','til','tumor','sTIL']],how='inner')
from zipfile import ZipFile
with ZipFile('replication/cache/maps.zip') as z:
    maps={Path(k).name[:23] for k in z.namelist() if k.endswith('.png') and 'MACOSX' not in k and '/tumor_til_map/' in k}
assert len(joint)==324 and joint.Slide.isin(maps).all()
joint['whole']=joint.lymph/joint.tissue
joint['within']=joint.til/joint.tumor
altgaps=[gap(joint,k) for k in ('til_percentage','whole','within','sTIL')]
print('Matched scores',altgaps)
np.testing.assert_allclose(altgaps,[.148,.080,.060,.037],atol=5e-4)

def matrices(t,e,stratum,X,interactions):
    # Each row is one Efron denominator, each column is one patient.
    risk=[];xevent=[];time=[]
    for j in np.unique(stratum):
        incl=stratum==j
        for day in np.unique(t[(e==1)&incl]):
            event=(e==1)&(t==day)&incl
            active=(t>=day)&incl
            for k,b in enumerate(np.flatnonzero(event)):
                risk.append(active-event*(k/event.sum()))
                xevent.append(b);time.append(day)
    W=np.array(risk)
    xx=np.broadcast_to(X,(len(time),*X.shape))
    if interactions:
        tt=np.log((np.array(time)+30)/395.25)
        xx=np.concatenate([xx,tt[:,None,None]*xx[:,:,:interactions]],axis=2)
    return W,xx,xx[np.arange(len(time)),xevent].sum(0)

def coxfit(t,e,g,X,interactions,pen):
    W,Xi,Q=matrices(t,e,g,X,interactions)
    def obj(beta):
        eta=Xi@beta
        mu=W*np.exp(eta)
        d=mu.sum(1)
        wt=mu/d[:,None]
        value=np.log(d).sum()-Q@beta+.5*(pen*beta)@beta
        grad=np.einsum('ij,ijk->k',wt,Xi)-Q+pen*beta
        return value,grad
    opt=minimize(obj,np.zeros(len(Q)),method='BFGS',jac=True,options={'gtol':1e-8,'maxiter':200})
    assert abs(opt.jac).max()<1e-4,abs(opt.jac).max()
    return opt.x

def predict(frame,X):
    time=frame.days.to_numpy(float);end=730.5
    death=(frame.event.eq(1)&frame.days.le(end)).to_numpy()
    y=death.astype(int)
    pred=np.zeros(len(frame));cv=RepeatedStratifiedKFold(n_splits=5,n_repeats=10,random_state=73051)
    for tr,te in cv.split(X,y):
        beta=coxfit(time[tr],y[tr],np.zeros(len(tr)),X[tr],0,np.ones(X.shape[1]))
        tr_risk=np.exp(X[tr]@beta)
        H=sum(1/tr_risk[time[tr]>=t].sum() for t in time[tr][death[tr]])
        pred[te]+=(1-np.exp(-H*np.exp(X[te]@beta)))/10
    # Direct product-limit case masses at event times, equal mass among controls.
    sw=np.zeros(len(y));surv=1
    for t in np.unique(time[death]):
        ids=(time==t)&death
        sw[ids]=surv/np.sum(time>=t)
        surv-=sw[ids].sum()
    sw[time>end]=surv/np.sum(time>end)
    assert np.isclose(sw.sum(),1)
    ctrl=pred[time>end];cases=pred[death]
    num=((cases[:,None]>ctrl)+(cases[:,None]==ctrl)*.5).mean(1)
    auc=sw[death]@num/(1-surv)
    cov=np.column_stack((np.ones(len(y)),logit(pred)))
    slope=root(lambda p:cov.T@(sw*(y-expit(cov@p))),[0,1])
    assert slope.success
    return [pred.mean(),1-surv,auc,sw@((y-pred)**2),slope.x[1]]

coeff=pd.read_csv('upgrade/survival/results/coefficients.csv')
bands=pd.read_csv('upgrade/survival/results/bands.csv')
perf=pd.read_csv('prediction/results/performance.csv')
for ext in [False,True]:
    cohort='MSI' if ext else 'colon'
    c=d.loc[(d.days>0)].dropna(subset=['event','age','stage','gender']+(['m','diff'] if ext else [])).copy()
    c=c.assign(key=c.index).sort_values(['days','key'],ascending=[False,True])
    t,e=c.days.to_numpy(float),c.event.to_numpy(int)
    assert (len(c),sum(e))==((340,74) if ext else (366,79))
    print('cohort',cohort,'n/deaths overall, deaths by 2y, controls, censored',len(c),sum(e),sum(e[t<=730]),sum(t>730),sum(1-e[t<=730]))
    X=np.column_stack([c.S,c.E,(c.age-65)/10,c.sex,c.stage=='II',c.stage=='III',c.stage=='IV'])
    if ext:X=np.column_stack((X,c['diff']))
    for ai in [0,1]:
        tdep=2 if ext else 1
        xx=np.column_stack([X,c.til_percentage/10]) if ai else X.copy()
        strata=c.m.to_numpy(int) if ext else np.zeros(len(c))
        estimate=coxfit(t,e,strata,xx,tdep,np.r_[np.zeros(xx.shape[1]),np.ones(tdep)])
        expected=coeff[(coeff.cohort==cohort)&(coeff.AI_included==ai)]
        np.testing.assert_allclose(estimate,expected.beta.to_numpy(),rtol=0,atol=2e-6)
        print('  log-time model AI',ai,'max beta difference',np.max(np.abs(estimate-expected.beta.to_numpy())))
        a=bands.loc[(bands.cohort==cohort)&(bands.AI_included==ai)]
        assert np.array_equal(np.sum(t[None,:]>=a.day.values[:,None],axis=1),a.at_risk.to_numpy())
        for j in range(tdep):
            vals=a.loc[a.term==['stromal','epithelial'][j]]
            calc=estimate[j]+estimate[-tdep+j]*np.log((vals.day+30)/395.25)
            np.testing.assert_allclose(calc,vals.beta,atol=4e-6,rtol=0)
        if ext:xx=np.column_stack([xx,c.m]);xx[:,7]-=2
        pred=predict(c,xx)
        p=perf[(perf.cohort==('extended' if ext else 'core'))&(perf.model==('both' if ai else 'epithelial'))].set_index('metric').value
        vals=p.loc[['predicted','observed','AUC','Brier','slope']].values
        print('  prediction', np.round(pred,6), 'max discrepancy',max(abs(vals-pred)))
        np.testing.assert_allclose(pred,vals,atol=5e-6,rtol=0)
print('PASS. Source joins, primary rank statistic with interval, paired sensitivity, adjusted Efron coefficients, time curves, risk sets and all 20 prediction point estimates. No patient-level outputs.')
