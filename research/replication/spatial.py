"""Reconstruct area measures from the 347 public COAD maps and explore distance bands.
The mask edge is an algorithm-defined proxy. It has not been validated as the invasive front.
"""
from contrast import here,base,cache,out,fetch,rng
import hashlib,requests
from zipfile import ZipFile
from pathlib import Path
from PIL import Image
from io import BytesIO
import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt
from scipy.stats import rankdata
from contrast import corr

def source():
    f=cache/'maps.zip'
    if not f.exists():
        r=requests.get('https://zenodo.org/records/21985179/files/TCGA_COAD_tissue_level_map.zip?download=1',timeout=180)
        r.raise_for_status()
        f.write_bytes(r.content)
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='a09481702053093ae078f415a89300c0aed8527b7144ae3187adcf7bc3dcdd2d'
    return ZipFile(f)
def masks(z,name):
    a=np.asarray(Image.open(BytesIO(z.read(name))).convert('RGB'))
    r,g,b=a.transpose(2,0,1)
    tissue=b!=255
    tumor=(b==0)&(r==255)
    lymph=g==0
    assert (tissue & ~tumor).any()
    dist=50*distance_transform_edt(~(tissue & ~tumor))
    return tissue,tumor,lymph,dist
def scores(x):
    r=rankdata(x,axis=-1)
    e,s=r[:,0],r[:,1]
    res={}
    for k,v in zip(['edge','interior'],[r[:,2],r[:,3]]):
        res[k+'_ep']=corr(v,e)
        res[k+'_st']=corr(v,s)
        res[k+'_gap']=res[k+'_st']-res[k+'_ep']
    for a in ['ep','st','gap']:
        res['interior_minus_edge_'+a]=res['interior_'+a]-res['edge_'+a]
    res['fraction_diff_pp']=np.mean(x[:,3]-x[:,2],axis=-1)
    return pd.DataFrame(res)
if __name__=='__main__':
    z=source()
    m=fetch().set_index('patient_id')
    d=pd.read_csv(cache/'overlap.csv')
    names=sorted(k for k in z.namelist() if k.endswith('.png') and 'MACOSX' not in k and '/tumor_til_map/' in k)
    assert len(names)==347
    rows=[]
    for name in names:
        ident=Path(name).name[:12]
        assert Path(name).name[12:23]=='-01Z-00-DX1'
        tissue,tumor,lymph,dist=masks(z,name)
        assert np.array_equal([tissue.sum(),tumor.sum(),lymph.sum(),(tumor&lymph).sum()],m.loc[ident,['tissue','tumor','lymph','til']].to_numpy())
        for cut in [250,500]:
            row=dict(patient_id=ident,cut=cut,path=name)
            for k,b in [('edge',tumor&(dist<=cut)),('interior',tumor&(dist>cut))]:
                row[k+'_n']=b.sum()
                row[k]=100*lymph[b].mean() if b.any() else np.nan
            rows.append(row)
    a=pd.DataFrame(rows)
    a.to_csv(cache/'bands.csv',index=False)
    results=[]
    for cut in [250,500]:
        h=d.merge(a[a.cut==cut],on='patient_id',validate='one_to_one')
        assert len(h)==len(d)
        q=h[(h.edge_n>=100)&(h.interior_n>=100)].copy()
        x=q[['TIL_grade','stromal_grade','edge','interior']].to_numpy()
        point=scores(x.T[None,:,:]).iloc[0]
        b=pd.concat([scores(x[rng.integers(len(x),size=(200,len(x)))].transpose(0,2,1)) for _ in range(50)])
        assert np.isfinite(b).all().all()
        results.append(pd.DataFrame(dict(cut=cut,n=len(x),point=point,lo=b.quantile(.025),hi=b.quantile(.975))))
        print(cut,len(q),q[['edge','interior','edge_n','interior_n']].median())
    r=pd.concat(results)
    print(r.round(4))
    r.to_csv(out/'spatial.csv',index_label='measure')
