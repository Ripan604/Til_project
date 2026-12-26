"""Run a locked external transfer check. No training or tuning on Finnish images."""
from validate import *
from finnish_source import acquire
import os
torch.set_num_threads(2)
def main():
    assert (out/'design.json').exists()
    zipf=zipfile.ZipFile(acquire())
    names=[n for n in zipf.namelist() if n.lower().endswith(('.jpg','.jpeg'))]
    assert len(names)==2770
    labs=['Stroma','Tumor','Other']
    gt=np.array([labs.index(f.split('/')[-2]) for f in names])
    idx=np.array([labs.index({'TUM':'Tumor','STR':'Stroma'}.get(k,'Other')) for k in classes])
    k,d,scale,clf=prepare()
    with np.load(cache/'probes.npz',allow_pickle=False) as src:
        hs={hashlib.sha256(x).digest() for x in src['train']}
    predictions=[[],[]];runtime=np.zeros(2);hashes=set()
    st=time.perf_counter()
    for i in range(0,len(names),16):
        patches=[]
        for name in names[i:i+16]:
            rgb=np.asarray(Image.open(io.BytesIO(zipf.read(name))).convert('RGB'))
            assert rgb.shape==(224,224,3)
            hashes.add(hashlib.sha256(rgb).digest())
            patches.append(rgb)
        img=np.stack(patches)
        for j,args in enumerate([(k,img),(d,img,scale,clf)]):
            a=time.perf_counter();predictions[j].extend(idx[inference(*args)]);runtime[j]+=time.perf_counter()-a
        if i%320==0:print(i,round(time.perf_counter()-st,3),flush=True)
    print('distinct pixel hashes',len(hashes),'overlap with 864 training patches',len(hs&hashes))
    result=[]
    for j,name in enumerate(['Kather','DenseNet']):
        pred=predictions[j]
        cm=confusion_matrix(gt,pred,labels=np.arange(3))
        pd.DataFrame(cm,index=labs,columns=labs).to_csv(out/(name+'_Finland.csv'))
        m=dict(model=name,n=int(cm.sum()),unique_rgb=len(hashes),overlap_864=len(hs&hashes),accuracy=cm.trace()/cm.sum(),macro_F1=np.mean(2*cm.diagonal()/(cm.sum(1)+cm.sum(0))),ms_per_tile=1000*runtime[j]/len(names))
        for label,den in [('precision',cm.sum(0)[0]),('recall',cm.sum(1)[0])]:
            p=cm[0,0]/den;m[label]=p;m[label+'_lo'],m[label+'_hi']=wilson(p,den)
        result.append(m);print(m,flush=True)
    pd.DataFrame(result).to_csv(out/'external.csv',index=False)
if __name__=='__main__':
    with threadpool_limits(limits=1,user_api='blas'),torch.inference_mode():main()
