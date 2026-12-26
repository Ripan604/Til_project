"""Patch-level development comparison. Run after design.py. No WSIs or patient linkage."""
from manifest import base,root,digest
from design import wilson
import numpy as np,pandas as pd,io,hashlib,time,json,zipfile,sys
V=root/'extension/vision'
sys.path.insert(0,str(V))
from models import classes,cache,torch,nn,cv2,tissue_model
from colour import lab,mac
from torchvision.models import densenet121
from PIL import Image
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix
from threadpoolctl import threadpool_limits
out=base/'results'; local=base/'cache'
torch.set_num_threads(4);torch.set_num_interop_threads(1)
def prepare():
    model=tissue_model().to(memory_format=torch.channels_last)
    other=densenet121(weights=None)
    fn=cache/'hub/checkpoints/densenet121-a639ec97.pth'
    wt=torch.load(fn,map_location='cpu',weights_only=True)
    import re
    wt={re.sub(r'(norm|relu|conv)\.([12])\.',r'\1\2.',k):v for k,v in wt.items()}
    other.load_state_dict(wt,strict=True)
    other.classifier=nn.Identity();other.eval().to(memory_format=torch.channels_last)
    a=np.load(cache/'DenseNet-121-features.npy',allow_pickle=False)
    scale=StandardScaler().fit(a[:864])
    clf=LogisticRegression(C=1,solver='lbfgs',max_iter=2000).fit(scale.transform(a[:864]),np.repeat(np.arange(9),96))
    return model,other,scale,clf
def inference(model,raw,scale=None,clf=None):
    x=torch.from_numpy(np.ascontiguousarray(raw)).permute(0,3,1,2).float()/255.
    if scale is not None:x=(x-torch.tensor([.485,.456,.406])[None,:,None,None])/torch.tensor([.229,.224,.225])[None,:,None,None]
    y=model(x.contiguous(memory_format=torch.channels_last)).numpy()
    if scale is not None:return clf.predict(scale.transform(y))
    return y.argmax(1)
def transfer(raw,mode,target):
    mu,sd,mat,hi=target
    try:
        if mode=='Reinhard':
            if int((raw.min(2)<215).sum())<501:return raw,True
            t,m,s,d=lab(raw)
            if min(d)<=1e-8:return raw,True
            t[m]=(t[m]-s)*sd/d+mu
            img=(cv2.cvtColor(t,cv2.COLOR_LAB2RGB).clip(0,1)*255).round().astype('uint8')
            img[~m]=raw[~m]
        else:
            _,quant,c=mac(raw)
            if min(quant)<=1e-8:return raw,True
            img=(256*np.exp(np.clip(-((c*hi/quant)@mat.T),-50,50))-1).clip(0,255).round().astype('uint8').reshape(raw.shape)
        return img,False
    except (AssertionError,ValueError,np.linalg.LinAlgError,FloatingPointError):return raw,True
def summary(cm):
    n=cm.sum();diag=cm.diagonal();t=cm.sum(1);p=cm.sum(0)
    m=dict(patches=int(n),accuracy=diag.sum()/n,macro_F1=np.mean(2*diag/(t+p)))
    for name,i,den in [('precision',7,p),('recall',7,t),('background_recall',0,t)]:
        v=diag[i]/den[i] if den[i] else float('nan');m[name]=v
        m[name+'_lo'],m[name+'_hi']=wilson(v,den[i]) if den[i] else (np.nan,np.nan)
    m.update(muscle_to_stroma=int(cm[6,7]),muscle=int(t[6]),bg_correct=int(cm[0,0]),stroma_correct=int(cm[7,7]),stroma_pred=int(p[7]),stroma_true=int(t[7]))
    m['eligible']=bool(m['precision']>=.75 and m['recall']>=.75 and m['background_recall']>=.9)
    return m
def target_and_hashes():
    with np.load(cache/'probes.npz',allow_pickle=False) as src:
        a=src['train'];hs={hashlib.sha256(x).digest() for x in a}
        t=a[288:384].copy(); del a
    return (*lab(t)[2:],*mac(t)[:2]),hs
def store(df):
    df.to_csv(out/'patch_performance.csv',index=False)
def run():
    assert (out/'design.json').exists()
    k,d,scale,clf=prepare();print('models ready',flush=True)
    target,hs=target_and_hashes()
    zipf=zipfile.ZipFile(cache/'CRC-VAL-HE-7K.zip')
    names=[f for f in zipf.namelist() if f.endswith('.tif')]
    assert len(names)==7180
    truth=np.array([classes.index(f.split('/')[1]) for f in names])
    reports=[];rawpred=None
    for mode in ['Raw','Reinhard','Macenko']:
        st=time.perf_counter();failure=[];scores=[[],[]];run_time=np.zeros(2)
        f=local/(mode+'.npz')
        if f.exists():
            with np.load(f) as z:
                assert np.array_equal(truth,z['truth'])
                pred=z['pred'];failure=z['failure'];run_time=z['run_time'];elapsed=float(z['elapsed'])
        else:
            for i in range(0,len(names),16):
                tiles=[]
                for name in names[i:i+16]:
                    rgb=np.asarray(Image.open(io.BytesIO(zipf.read(name))).convert('RGB'))
                    assert rgb.shape==(224,224,3)
                    assert hashlib.sha256(rgb).digest() not in hs
                    rgb,flag=(rgb,False) if mode=='Raw' else transfer(rgb,mode,target)
                    tiles.append(rgb);failure.append(flag)
                img=np.stack(tiles)
                for j,args in enumerate([(k,img),(d,img,scale,clf)]):
                    a=time.perf_counter()
                    scores[j].extend(inference(*args));run_time[j]+=time.perf_counter()-a
                if i%320==0:print(mode,i,round(time.perf_counter()-st,2),run_time,flush=True)
            elapsed=time.perf_counter()-st
            pred=np.array(scores)
            np.savez(f,pred=pred,truth=truth,failure=failure,run_time=run_time,elapsed=elapsed)
        if mode=='Raw':rawpred=pred.copy()
        for j,model in enumerate(['Kather','DenseNet']):
            cm=confusion_matrix(truth,pred[j],labels=np.arange(9))
            if mode=='Raw' and j==0:
                old=pd.read_csv(V/'results/validation_confusion.csv',index_col=0)
                assert np.array_equal(cm,old.to_numpy())
            pd.DataFrame(cm,index=classes,columns=classes).to_csv(out/(model+'_'+mode+'.csv'))
            m=summary(cm)
            reports.append(dict(model=model,method=mode,unchanged=np.mean(pred[j]==rawpred[j]),fallback=int(sum(failure)),ms_per_tile=run_time[j]*1000/len(names),both_models_elapsed_seconds=elapsed,**m))
            print(model,mode,m,flush=True)
        store(pd.DataFrame(reports))
if __name__=='__main__':
    with threadpool_limits(limits=1,user_api='blas'),torch.inference_mode():run()
