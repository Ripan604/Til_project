"""Frozen, untuned 9-class evaluation on all CRC-VAL-HE-7K tiles.
May stream from complete CRC-checked chunks while download finishes. Only the
complete archive with the expected MD5 can produce a final benchmark.
"""
from models import cache, root, classes, tissue_model, tissue
import pandas as pd,numpy as np,time,hashlib
from zipfile import ZipFile
from PIL import Image
from io import BytesIO
from sklearn.metrics import classification_report,roc_auc_score,confusion_matrix
from pathlib import Path
from range_download import size,unit,part,dest
out=root/'results';out.mkdir(exist_ok=True)
def chunks():
    # Use the ZipFile central directory in the final archive segment.
    z=ZipFile(part/'95')
    blocks=set()
    for i in range(96):
        p=part/str(i)
        if p.is_file() and p.stat().st_size==min(unit,size-i*unit):blocks.add(i)
    for j,a in enumerate(z.infolist()):
        if not a.filename.lower().endswith('.tif'):continue
        end=a.header_offset+95*unit+a.compress_size+500
        start=a.header_offset+95*unit
        if start//unit not in blocks or end//unit not in blocks:continue
        yield a.filename,start,end
    z.close()
def process():
    m=tissue_model()
    seen={}
    while True:
        full=dest.is_file()
        if full:
            with open(dest,'rb') as f:
                h=hashlib.md5()
                for v in iter(lambda:f.read(2**20),b''):h.update(v)
                assert h.hexdigest()=='2fd1651b4f94ebd818ebf90ad2b6ce06'
            archive=ZipFile(dest)
            files=[p for p in archive.namelist() if p.lower().endswith('.tif')]
        elif (part/'95').exists():
            archive=ZipFile(part/'95')
            # ZipFile validates the CRC of every extracted member.
            class Chunks:
                pos=0
                def seek(self,k):self.pos=k
                def tell(self):return self.pos
                def seekable(self):return True
                def read(self,n):
                    x=self.pos+95*unit
                    data=b''
                    while len(data)<n:
                        with open(part/str(x//unit),'rb') as f:
                            f.seek(x%unit);u=f.read(n-len(data));assert u
                        data+=u;x+=len(u)
                    self.pos+=len(data)
                    return data
                def close(self):pass
            archive.fp.close();archive.fp=Chunks()
            files=[p for p,*_ in chunks()]
        else:
            time.sleep(10);continue
        paths=[p for p in files if p not in seen]
        for i in range(0,len(paths),32):
            names=paths[i:i+32]
            batch=[];hashes=[]
            for p in names:
                b=archive.read(p)
                hashes.append(hashlib.sha256(b).hexdigest())
                batch.append(np.asarray(Image.open(BytesIO(b)).convert('RGB')))
            probs=tissue(m,np.stack(batch))
            for k,v,h in zip(names,probs,hashes):seen[k]=(v,h)
        archive.close()
        print('tiles checked',len(seen),flush=True)
        if full:break
        time.sleep(12)
    with ZipFile(dest) as archive:
        assert len(files)==len(seen)==7180
        for p in files:assert hashlib.sha256(archive.read(p)).hexdigest()==seen[p][1]
    y=np.array([classes.index(x.split('/')[1]) for x in files])
    prob=np.array([seen[x][0] for x in files]);pred=prob.argmax(1)
    cm=confusion_matrix(y,pred,labels=list(range(9)))
    pd.DataFrame(cm,index=classes,columns=classes).to_csv(out/'validation_confusion.csv')
    table=pd.DataFrame(classification_report(y,pred,target_names=classes,output_dict=True,zero_division=0)).T
    for j,k in enumerate(classes):table.loc[k,'AUC_ovr']=roc_auc_score(y==j,prob[:,j])
    table.loc['macro avg','AUC_ovr']=roc_auc_score(y,prob,multi_class='ovr')
    table.loc['accuracy',['precision','recall','support']]=[np.nan,np.nan,len(y)]
    table.to_csv(out/'validation_metrics.csv')
    print(table.round(4).to_string())
if __name__=='__main__':process()
