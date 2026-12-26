"""Cross-check paired clinical results against source tables and maps.
Run after contrast.py and spatial.py. This file also computes adjusted rank contrasts.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from PIL import Image
from scipy.stats import spearmanr,rankdata
from contrast import here,base,cache,out,fetch

def check_slides(d):
    meta=fetch().set_index("patient_id")
    saltz=pd.read_excel(base/"prognosis/cache/til.xlsx").set_index("ParticipantBarcode")
    with ZipFile(cache/"maps.zip") as z:
        ids={}
        for fn in z.namelist():
            if not fn.endswith(".png") or "/tumor_til_map/" not in fn or "MACOSX" in fn:continue
            slide=Path(fn).name[:23]
            pid=slide[:12]
            assert pid not in ids
            ids[pid]=slide
            # Count each exact RGB combination, independently of spatial.py.
            img=Image.open(BytesIO(z.read(fn))).convert("RGB")
            colors={v:k for k,v in img.getcolors(16)}
            tissue=sum(count for key,count in colors.items() if key!=(255,255,255))
            tumor=colors.get((255,0,0),0)+colors.get((255,255,0),0)
            lymph=colors.get((255,0,0),0)+colors.get((200,0,0),0)
            both=colors.get((255,0,0),0)
            ref=meta.loc[pid,["tissue","tumor","lymph","til"]]
            assert np.array_equal([tissue,tumor,lymph,both],ref.to_numpy())
    assert len(ids)==347 and d.patient_id.nunique()==len(d)==324
    for p in d.patient_id:
        assert saltz.at[p,'Slide']==ids[p]
    print('347 maps passed independent RGB checks. All 324 paired AI slide barcodes agree.')
    x=pd.read_csv(out/"contrasts.csv",index_col=0)
    for k in ['TIL_pct','regional','restricted','sTIL']:
        ep=spearmanr(d[k],d.TIL_grade).statistic
        st=spearmanr(d[k],d.stromal_grade).statistic
        for term,score in zip(['ep','st','difference'],[ep,st,st-ep]):
            assert abs(x.at[k+'_'+term,'point']-score)<1e-10
    bands=pd.read_csv(cache/'bands.csv')
    estimates=pd.read_csv(out/'spatial.csv')
    for cut,expected in [(250,324),(500,320)]:
        y=d.merge(bands.query('cut==@cut and edge_n>=100 and interior_n>=100'),on='patient_id',validate='one_to_one')
        assert len(y)==expected
        row=estimates.query('measure=="fraction_diff_pp" and cut==@cut').iloc[0]
        assert np.isclose((y.interior-y.edge).mean(),row.point)
        for k in ['interior','edge']:
            for e,c in [('ep','TIL_grade'),('st','stromal_grade')]:
                a=estimates[estimates.cut==cut].set_index('measure').loc[k+'_'+e]
                assert np.isclose(spearmanr(y[k],y[c]).statistic,a.point)
    print('Cross-method and distance-band associations verified.')

def adjusted(d):
    # Conditional rank associations adjusted for age (linear in years),
    # sex and stage (categorical). Refresh all ranks per bootstrap draw.
    a=d.dropna(subset=['age','sex','stage']).copy()
    assert len(a)==381
    m=a[['TIL_pct','TIL_grade','stromal_grade']].to_numpy()
    cov=np.column_stack([np.ones(len(a)),(a.age-65)/10,a.sex=='MALE',
                         *(a.stage==k for k in ['II','III','IV'])])
    def once(i):
        y=rankdata(m[i],axis=0)
        x=cov[i]
        resid=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
        e,s=np.corrcoef(resid.T)[0,1:3]
        return [e,s,s-e]
    point=once(np.arange(len(a)))
    rng=np.random.default_rng(20915)
    b=[once(rng.integers(len(a),size=len(a))) for i in range(10000)]
    low,high=np.quantile(b,[.025,.975],axis=0)
    x=pd.DataFrame(dict(measure=['epithelial','stromal','difference'],n=len(a),point=point,lo=low,hi=high))
    x.to_csv(out/'adjusted_ranks.csv',index=False)
    print(x.to_string(index=False))

if __name__=='__main__':
    check_slides(pd.read_csv(cache/'overlap.csv'))
    adjusted(pd.read_csv(base/'paired/cache/manual_paired.csv'))
