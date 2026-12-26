"""Small fixed ImageNet feature probes, CPU only. This is not the TCGA model."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="4"
from models import torch,nn,cache,root,classes,np
from torchvision import models as tv
import hashlib,requests,time,pandas as pd
from sklearn.metrics import classification_report,confusion_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
torch.hub.set_dir(str(cache/'hub'))
torch.set_num_threads(4)
def normalize(images):
    x=torch.from_numpy(images.copy()).permute(0,3,1,2).float()/255
    return (x-torch.tensor([.485,.456,.406])[None,:,None,None])/torch.tensor([.229,.224,.225])[None,:,None,None]
def vit():
    import timm
    from safetensors.torch import load_file
    fn=cache/'deit.safetensors'
    if not fn.exists():
        r=requests.get('https://huggingface.co/timm/deit_tiny_patch16_224.fb_in1k/resolve/80e968688553f219e4a86f940ed945a23709c16f/model.safetensors',timeout=120)
        r.raise_for_status()
        fn.write_bytes(r.content)
    m=timm.create_model('deit_tiny_patch16_224.fb_in1k',pretrained=False)
    m.load_state_dict(load_file(str(fn)),strict=True)
    m.reset_classifier(0)
    return m.eval()
def build(key):
    if key=='DeiT-Tiny':return vit(),cache/'deit.safetensors'
    name,weight={'ResNet-18':(tv.resnet18,tv.ResNet18_Weights.DEFAULT),
        'DenseNet-121':(tv.densenet121,tv.DenseNet121_Weights.DEFAULT),
        'EfficientNet-B0':(tv.efficientnet_b0,tv.EfficientNet_B0_Weights.DEFAULT)}[key]
    fn=cache/'hub'/'checkpoints'/weight.url.split('/')[-1]
    if not fn.exists():
        fn.parent.mkdir(parents=True,exist_ok=True)
        r=requests.get(weight.url,timeout=120)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest().startswith(fn.stem.split('-')[-1])
        fn.write_bytes(r.content)
    assert hashlib.sha256(fn.read_bytes()).hexdigest().startswith(fn.stem.split('-')[-1])
    m=name(weights=weight)
    if key=='ResNet-18':m.fc=nn.Identity()
    else:m.classifier=nn.Identity()
    return m.eval().to(memory_format=torch.channels_last),fn
keys=['ResNet-18','DenseNet-121','EfficientNet-B0','DeiT-Tiny']
def run():
    out=root/'results'
    rows=[]
    for k in keys:
        print(k,flush=True)
        m,f=build(k)
        sha=hashlib.sha256(f.read_bytes()).hexdigest()
        print('checkpoint',sha,flush=True)
        if not (cache/'probes.npz').is_file():raise FileNotFoundError('Run probe_data.py first.')
        data=np.load(cache/'probes.npz')
        train=data['train'];test=data['test']
        x=np.concatenate([train,test])
        assert x.shape==(1314,224,224,3)
        path=cache/(k+'-features.npy')
        if not path.exists():
            feat=[]
            with torch.inference_mode():
                for j in range(0,len(x),24):
                    feat.append(m(normalize(x[j:j+24])).numpy())
                    if j%240==0:print(k,j,flush=True)
            a=np.concatenate(feat)
            np.save(path,a)
        a=np.load(path)
        scale=StandardScaler().fit(a[:864])
        model=LogisticRegression(C=1,solver='lbfgs',max_iter=2000)
        with threadpool_limits(limits=1):
            model.fit(scale.transform(a[:864]),np.repeat(np.arange(9),96))
            pred=model.predict(scale.transform(a[864:]))
        gt=np.repeat(np.arange(9),50)
        s=classification_report(gt,pred,target_names=classes,output_dict=True,zero_division=0)
        rows.append(dict(encoder=k,width=a.shape[1],accuracy=s['accuracy'],macro_F1=s['macro avg']['f1-score'],STR_recall=s['STR']['recall'],STR_precision=s['STR']['precision'],niter=int(model.n_iter_[0]),sha256=sha))
        pd.DataFrame(confusion_matrix(gt,pred),index=classes,columns=classes).to_csv(out/(k+'_test.csv'))
        pd.DataFrame(rows).to_csv(out/'probes.csv',index=False)
        print(rows[-1],flush=True)
if __name__=='__main__':run()