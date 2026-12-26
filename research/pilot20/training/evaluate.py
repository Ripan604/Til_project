"""Apply the final network, choose cut point only in CoNSeP, then score DigestPath.
All uncertainty estimates resample complete image fields. No outcome data enter this code.
"""
from network import Net,readrow,preprocess,tensor,torch,cv2,np,Path,csv,json
from scipy.stats import rankdata
import pandas as pd
MODEL='network_1800.pt'
@torch.inference_mode()
def predict(model,im):
    h,w=im.shape[:2]
    # score centre 256 of 320 with reflect padding to limit edge artefacts
    x=np.pad(preprocess(im),((32,32+(-h)%256),(32,32+(-w)%256),(0,0)),mode='reflect')
    dest=np.zeros(x.shape[:2],dtype=np.float32)
    coords=[(i,j) for i in range(0,h,256) for j in range(0,w,256)]
    for k in range(0,len(coords),8):
        batch=coords[k:k+8]
        patches=[x[i:i+320,j:j+320] for i,j in batch]
        probs=model(tensor(patches)).sigmoid().numpy()[:,32:-32,32:-32]
        for (i,j),p in zip(batch,probs):
            dest[i:i+256,j:j+256]=p
    return dest[:h,:w]
def run_split(model,d):
    hist=[]
    for name in d.name:
        im,y=readrow(name)
        p=predict(model,im)
        # integer bin 0..999, score cut k/1000 includes p>=k/1000
        b=np.minimum(np.floor(p*1000),999).astype('int32')
        hist.append(np.bincount((b+1000*y.astype('int32')).ravel(),minlength=2000).reshape(2,-1))
        np.save('cache/'+name+'_bins.npy',b.astype(np.uint16))
    return np.stack(hist)
def metrics(h):
    n,p=h[...,0,:],h[...,1,:]
    f=np.cumsum(n[...,::-1],axis=-1)[...,::-1];t=np.cumsum(p[...,::-1],axis=-1)[...,::-1]
    allp=t[...,:1];alln=f[...,:1]
    return t,f,allp,alln
def confusion(h,k):
    t,f,P,N=metrics(h)
    return np.stack([t[...,k],f[...,k],P[...,0]-t[...,k],N[...,0]-f[...,k]],axis=-1)
def scores(cts):
    t,f,miss,neg=np.moveaxis(cts,-1,0)
    return np.stack([2*t/(2*t+f+miss),t/(t+f+miss),t/(t+f),t/(t+miss),(t+neg)/(t+neg+f+miss)],axis=-1)
def cor(x,y):
    a=x-x.mean(-1,keepdims=True);b=y-y.mean(-1,keepdims=True)
    return (a*b).sum(-1)/np.sqrt((a*a).sum(-1)*(b*b).sum(-1))
def agreement(x,y):
    diff=y-x;bias=diff.mean(-1);sd=diff.std(-1,ddof=1)
    n=x.shape[-1]
    bms=2*((x+y)/2).var(-1,ddof=1)
    ems=sd**2/2
    jms=n*bias**2/2
    icc=(bms-ems)/(bms+ems+2*(jms-ems)/n)
    return np.stack([bias,abs(diff).mean(-1),bias-1.96*sd,bias+1.96*sd,cor(x,y),
                     cor(rankdata(x,axis=-1),rankdata(y,axis=-1)),icc],axis=-1)
if __name__=='__main__':
    d=pd.read_csv('manifest.csv')
    v=d[d.split=='validation'].copy()
    e=d[d.split=='test'].copy()
    net=Net()
    net.load_state_dict(torch.load(MODEL,map_location='cpu',weights_only=True))
    net.to(memory_format=torch.channels_last).eval()
    grid=np.arange(50,1000,50)
    h=run_split(net,v)
    vals=np.stack([scores(confusion(h.sum(0),i)) for i in grid])
    k=int(grid[np.argmax(vals[:,0])])
    print('validation',k,vals.max(0)[0],flush=True)
    params={'model':MODEL,'threshold':k/1000,'validation_Dice':float(vals[:,0].max())}
    Path('operating_point.json').write_text(json.dumps(params,indent=2))
    H=run_split(net,e)
    cts=confusion(H,k)
    e[['tp','fp','fn','tn']]=cts
    e['ref']=100*e.area/e.pixels
    e['pred']=100*(e.tp+e.fp)/e.pixels
    e['dice']=scores(cts)[:,0]
    e.to_csv('fields.csv',index=False)
    x,y=e.ref.to_numpy(),e.pred.to_numpy()
    idx=np.random.default_rng(20261224).integers(len(e),size=(10000,len(e)))
    point=np.r_[scores(cts.sum(0)),agreement(x,y)]
    draws=np.c_[scores(cts[idx].sum(1)),agreement(x[idx],y[idx])]
    names='Dice IoU precision recall accuracy bias MAE lower_LoA upper_LoA Pearson Spearman ICC_A1'.split()
    df=pd.DataFrame(np.c_[point,np.percentile(draws,[2.5,97.5],axis=0).T],index=names,columns=['estimate','low','high'])
    print(df)
    df.to_csv('image_metrics.csv')
    sens=np.stack([scores(confusion(H.sum(0),i)) for i in grid])
    pd.DataFrame(np.c_[grid/1000,vals[:,0],sens],columns=['threshold','validation_Dice']+names[:5]).to_csv('thresholds.csv',index=False)
    t,f,P,N=metrics(H.sum(0))
    tpr=t/P;fpr=f/N;prec=t/np.maximum(t+f,1)
    auroc=np.trapz(np.r_[0,tpr[::-1]],np.r_[0,fpr[::-1]])
    ap=np.dot(-np.diff(np.r_[tpr,0]),prec)
    print('binned ROC/PR',auroc,ap)
    Path('area.json').write_text(json.dumps(dict(approx_AUROC=auroc,approx_AP=ap,n_bins=1000),indent=2))
    pd.DataFrame(dict(threshold=np.arange(1000)/1000,tpr=tpr,fpr=fpr,precision=prec)).to_csv('curve.csv',index=False)
    print(e[['ref','pred','dice']].describe(),cts.sum(0))
