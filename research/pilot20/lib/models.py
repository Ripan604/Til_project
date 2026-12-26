"""CPU loaders for the open TIAToolbox models. Download upstream sources with pinned checksums.
Weights from TIACentre/TIAToolbox_pretrained_weights. Model definitions from TIAToolbox v1.6.0.
This adapter avoids unrelated slide-server and notebook dependencies.
"""
from pathlib import Path
import sys,hashlib,requests
root=Path(__file__).resolve().parent
cache=root/'cache'
cache.mkdir(exist_ok=True)
if (cache/'packages').exists():sys.path.insert(0,str(cache/'packages'))
import torch
from torch import nn
import numpy as np
import cv2
from torchvision.models import resnet18
torch.set_num_threads(5)
cv2.setNumThreads(1)
device='cpu'
classes=['BACK','NORM','DEB','TUM','ADI','MUC','MUS','STR','LYM']
def load_weight(name,digest):
    p=cache/(name+'.pth')
    if not p.is_file():
        from fetch import fetch,urls
        fetch(next(k for k in urls if name in k))
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
    return torch.load(p,map_location='cpu',weights_only=True)

def tissue_model():
    m=resnet18(weights=None,num_classes=9)
    w=load_weight('resnet18-kather100k','5d80d1f7f5a547c89fae07eb38af0a3c08ee440208f7893c466a2a337cdd8f49')
    features=nn.Sequential(*list(m.children())[:-2])
    features.load_state_dict({k.removeprefix('feat_extract.'):v for k,v in w.items() if k.startswith('feat_extract.')},strict=True)
    m.fc.load_state_dict({k.removeprefix('classifier.'):v for k,v in w.items() if k.startswith('classifier.')},strict=True)
    return m.to(device).eval()

def tissue(m,rgb):
    x=torch.from_numpy(np.ascontiguousarray(rgb)).permute(0,3,1,2).float().div(255)
    assert x.shape[1:]==(3,224,224)
    with torch.inference_mode():return m(x.to(device)).softmax(1).cpu().numpy()

def get_bounding_box(mask):
    y,x=np.nonzero(mask)
    return np.array([x.min(),y.min(),x.max()+1,y.max()+1])

def source(name,digest):
    p=cache/(name+'.py')
    if not p.exists():
        r=requests.get('https://raw.githubusercontent.com/TissueImageAnalytics/tiatoolbox/v1.6.0/tiatoolbox/models/architecture/'+name+'.py',timeout=40)
        r.raise_for_status();p.write_bytes(r.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest.lower()
    return p.read_text(encoding='utf8')
def cell_model():
    utils=source('utils','BB6D230134B183172EE97FAC4D0D95FD7B13350C1BFBA4C5CEFC161B25F6C900')
    model=source('hovernet','9F466B9B02AFBB2C0D3B575C3E6946C7333F38C7987FC3D3E009A6B733E3DB4E')
    # Only replace framework imports. Keep original model layers and postprocessor.
    module={'__name__':'pinned_hovernet','get_bounding_box':get_bounding_box,'ModelABC':nn.Module}
    code=model[:model.index('from tiatoolbox.models.architecture.utils import')]+utils[utils.index('def centre_crop('):]+'\n'+model[model.index('class TFSamepaddingLayer'):]
    exec(compile(code,'tiatoolbox_v160_pinned','exec'),module)
    m=module['HoVerNet'](num_types=6,mode='fast')
    w=load_weight('hovernet_fast-pannuke','789b2be8bdaf532627f584a009f83b3ba06e04c0e55c1635252ff12785ef57e8')
    m.load_state_dict(w,strict=True)
    return m.to(device).eval()
def cells(m,x):
    assert x.shape[1:]==(256,256,3)
    maps=m.infer_batch(m,torch.from_numpy(np.ascontiguousarray(x)),device=device)
    assert maps[0].shape[1:3]==(164,164)
    return [m.postproc(list(entry)) for entry in zip(*maps)]
if __name__=='__main__':
    r=tissue_model()
    h=cell_model()
    print(tissue(r,np.full((1,224,224,3),255,np.uint8)))
    print('White field instances',len(cells(h,np.full((1,256,256,3),255,np.uint8))[0][1]))
