"""Assemble a limited local list of verified slide-mask pairs. Do not share this list."""
from acquire import *
import openslide, numpy as np
from PIL import Image
manifest=pd.read_csv(CACHE/'mask_check.csv').set_index('key')
with zipfile.ZipFile(maparchive()) as z:
 pairs=[];errs=[];mpps=[];sizes=[];sampled=[]
 for idx,r in subset().iloc[:13].iterrows():
  name=r.slide+'.svs'
  f=CACHE/name
  png=r.slide+'.png'
  if not f.exists() or png not in z.namelist():continue
  assert f.stat().st_size==r.file_size and hashlib.md5(f.read_bytes()).hexdigest()==r.md5sum
  row=manifest.loc[png]
  raw=z.read(png)
  assert row.sha256==hashlib.sha256(raw).hexdigest() and row.error_pct<1e-8 and row.count_error==0
  (CACHE/png).write_bytes(raw)
  img=Image.open(CACHE/png)
  with openslide.OpenSlide(str(f)) as svs:
   w,h=svs.dimensions
   x,y=[float(svs.properties['openslide.mpp-'+k]) for k in ['x','y']]
   assert 0.1<x<0.6 and abs(x-y)<1e-5
   stride=int(500/x)/10
   rem=[w/stride-img.width,h/stride-img.height]
   print('rank',idx,'mpp',x,'map excess source patches',rem)
   if min(rem)<-0.1 or max(rem)>1.05:
    print('excluded for geometric discrepancy',idx)
    continue
   mpps.append(x);errs.extend(rem);sizes.append(int(r.file_size));sampled.append(idx)
  pairs.append(dict(slide=name,mask=png))
 pd.DataFrame(pairs).to_csv(CACHE/'pairs.csv',index=False)
assert pairs
r={'ascending_file_size_rank_0_based':sampled,'n':len(pairs),'smallest_bytes':min(sizes),'largest_bytes':max(sizes),'mpp_range':[min(mpps),max(mpps)],'grid_residuals_in_patch_units':[min(errs),max(errs)]}
(BASE/'results/pair_qc.json').write_text(json.dumps(r,indent=2))
print('N pairs',len(pairs))