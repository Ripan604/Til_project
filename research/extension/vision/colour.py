"""Exploratory transfer to one fixed NCT training colour target. See COLOUR.md."""
from models import root,cache,tissue_model,tissue,classes,cv2
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits

def lab(x):
    rgb=x.reshape(-1,224,3)
    mask=(rgb.min(2)<215)
    t=cv2.cvtColor(rgb.astype('float32')/255,cv2.COLOR_RGB2LAB)
    v=t[mask]
    return t,mask,v.mean(axis=0,dtype='float64'),v.std(axis=0,dtype='float64')
def mac(x):
    y=-np.log((x.reshape(-1,3).astype('float32')+1)/256)
    dark=y[y.min(1)>.15]
    assert len(dark)>500
    val,v=np.linalg.eigh(np.cov(dark.T))
    basis=v[:,[2,1]]
    if np.mean(basis[:,0])<0:basis[:,0]*=-1
    a,b=(dark@basis).T
    q=np.percentile(np.arctan2(b,a),[1,99])
    matrix=basis@np.stack([np.cos(q),np.sin(q)])
    if matrix[0,0]<matrix[0,1]:matrix=matrix[:,::-1]
    assert np.linalg.cond(matrix)<100
    conc=(y@np.linalg.pinv(matrix).T)
    return matrix,np.percentile(conc,99,axis=0),conc
def main():
    df=pd.read_csv(cache/'fields.csv')
    x=np.load(cache/'probes.npz')['train'][288:384]
    mu,sd=lab(x)[2:]
    mat,hi=mac(x)[:2]
    cnn=tissue_model()
    by_slide=[]
    for name,sub in df.groupby('sample',sort=False):
        rgb=np.load(cache/(name+'.npz'))['raw']
        t,mask,mean,std=lab(rgb)
        t[mask]=(t[mask]-mean)*sd/std+mu
        r=(cv2.cvtColor(t,cv2.COLOR_LAB2RGB).clip(0,1)*255).round().astype('uint8').reshape(rgb.shape)
        r.reshape(-1,224,3)[~mask]=rgb.reshape(-1,224,3)[~mask]
        _,hi_s,c=mac(rgb)
        mac_img=(256*np.exp(-((c*hi/hi_s)@mat.T))-1).clip(0,255).round().astype('uint8').reshape(rgb.shape)
        for method,img in [('Raw',rgb),('Lab',r),('OD',mac_img)]:
            labels=np.array(classes)[tissue(cnn,img).argmax(1)]
            if method=='Raw':assert np.array_equal(labels,sub.label)
            d=sub.assign(pred=labels,method=method,unchanged=(labels==sub.label))
            by_slide.append(d)
    rng=np.random.default_rng(38233)
    rows=[]
    for k,d in pd.concat(by_slide).groupby('method',sort=False):
        for label in ['STR','LYM','TUM','DEB']:
            counts=d.assign(rate=100*d.pred.eq(label)).groupby(['sample','positive']).rate.mean().unstack()
            diff=(counts[1]-counts[0]).values
            a,b=np.percentile(rng.choice(diff,(10000,len(diff))).mean(1),[2.5,97.5])
            rows.append(dict(method=k,label=label,n=len(diff),agreement=d.unchanged.mean(),negative=counts[0].mean(),positive=counts[1].mean(),difference=diff.mean(),lower=a,upper=b))
    out=pd.DataFrame(rows)
    print(out.round(3).to_string(index=False))
    out.to_csv(root/'results/colour.csv',index=False)
if __name__=='__main__':
    with threadpool_limits(limits=1,user_api='blas'):main()