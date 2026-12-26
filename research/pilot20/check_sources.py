"""Local after inference only. Independent colour-count and coordinate checks."""
from source20 import *
from collections import Counter
from PIL import Image
from io import BytesIO
import csv
import numpy as np
def audit():
    if not __debug__:raise SystemExit('Assertions must be enabled.')
    rows=list(csv.DictReader((R/'slides.csv').open(encoding='utf8',newline='')))
    items=inputs()
    assert len(rows)==len(items)==20
    total=0
    with zipfile.ZipFile(C/'maps.zip') as z:
        for i,(v,r) in enumerate(zip(rows,items),1):
            assert v['code']==f'S{i:02}'
            asset=path(i,r)
            assert asset.stat().st_size==r['file_size'] and digest(asset,'md5')==r['md5sum']
            total+=asset.stat().st_size
            png=Image.open(BytesIO(z.read(r['map']))).convert('RGB')
            count=Counter({col:num for num,col in png.getcolors(maxcolors=500)})
            assert count[(255,0,0)]==int(v['til'])
            assert count[(255,255,0)]+count[(255,0,0)]==int(v['tumor'])
            assert count[(200,0,0)]+count[(255,0,0)]==int(v['lymph'])
            assert png.width*png.height-count[(255,255,255)]==int(v['tissue'])
            n=int(v['accepted']);edge=int(v['side_px'])
            with np.load(C/f'view{i:02}.npz',allow_pickle=False) as d:
                xy=d['xy']
                assert xy.shape==(n,2) and (xy>=0).all()
                assert len(np.unique(xy,axis=0))==n and not (xy%edge).any()
                assert np.all(xy+edge<=[int(v['width']),int(v['height'])])
                assert d['vis'].shape==(4,256,512,3)
            print(v['code'],'SVS verified; palette counts match; distinct grid positions',n)
    print('PASS. Total bytes of original slides',total)
if __name__=='__main__':audit()
