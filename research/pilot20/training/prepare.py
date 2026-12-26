"""Parse public Lizard fields, verify labels and hold out complete source collections."""
from zipfile import ZipFile
from scipy.io import loadmat
from pathlib import Path
import csv, cv2,io,hashlib
import numpy as np
from collections import Counter
role={'crag':'train','glas':'train','pannuke':'train','consep':'validation','dpath':'test'}
def prepare():
    Path('cache').mkdir(exist_ok=True)
    rows=[]
    with ZipFile('Lizard.zip') as z:
        names={Path(n).stem:n for n in z.namelist() if n.endswith('.png')}
        mats={Path(n).stem:n for n in z.namelist() if n.endswith('.mat')}
        assert len(names)==238 and names.keys()==mats.keys()
        print(z.read('lizard_labels/Lizard_Labels/README.md').decode())
        for name in sorted(names):
            src=name.split('_')[0]
            raw=z.read(names[name])
            im=cv2.imdecode(np.frombuffer(raw,np.uint8),cv2.IMREAD_COLOR)[:,:,::-1].copy()
            data=loadmat(io.BytesIO(z.read(mats[name])))
            m=data['inst_map'].astype('int32')
            ids=data['id'].astype('int32').ravel()
            cls=data['class'].ravel()
            assert im.shape[:2]==m.shape and min(m.shape)>=128
            assert np.array_equal(np.sort(ids),np.flatnonzero(np.bincount(m.ravel()))[1:]),name
            lookup=np.zeros(m.max()+1,dtype=np.uint8)
            lookup[ids]=(cls==3)
            y=lookup[m]
            rows.append(dict(name=name,source=src,split=role[src],height=len(m),width=m.shape[1],
                            nuclei=len(cls),lymphocytes=int((cls==3).sum()),area=int(y.sum()),
                            pixels=y.size,sha256=hashlib.sha256(im).hexdigest()))
            np.save('cache/'+name+'.npy',np.dstack((im,y)))
    assert len(set(r['sha256'] for r in rows))==len(rows)
    with open('manifest.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(Counter(r['split'] for r in rows))
if __name__=='__main__':prepare()
