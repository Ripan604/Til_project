"""Compare TCGA cases biospecimen diagnostic slide counts against GDC slide files.
Report the predeclared one-primary-diagnostic-slide analysis on paired patients.
"""
from acquire import *
import numpy as np
from scipy.stats import rankdata
out=BASE/'results'
out.mkdir(exist_ok=True)

def bio():
 p=CACHE/'gdc.json'
 if not p.is_file():
  prior=ROOT/'paired/cache/gdc.json'
  if prior.exists():p.write_bytes(prior.read_bytes())
  else:
   fields="submitter_id,project.project_id,samples.sample_type,samples.portions.slides.submitter_id,samples.portions.slides.percent_lymphocyte_infiltration,samples.portions.slides.percent_tumor_cells,samples.portions.slides.section_location"
   params={"filters":json.dumps({"op":"in","content":{"field":"project.project_id","value":["TCGA-COAD","TCGA-READ"]}}),"fields":fields,"size":1000}
   r=requests.get("https://api.gdc.cancer.gov/cases",params=params,timeout=120)
   r.raise_for_status()
   p.write_bytes(r.content)
 q=json.loads(p.read_bytes())
 assert not q.get("warnings")
 cases=q['data']['hits']
 assert len(cases)==len(set(c['submitter_id'] for c in cases))==q['data']['pagination']['total']
 records={c['submitter_id']:{s['submitter_id'] for t in c['samples'] if t.get("sample_type")=="Primary Tumor"
             for z in t.get("portions",[]) for s in z.get("slides",[]) if re.search(r'-DX\d+$',s['submitter_id'])} 
             for c in cases if c['project']['project_id']=='TCGA-COAD'}
 assert all(x[:12]==p for p in records for x in records[p])
 return records

def contrasts(d):
 a=d[['TIL_pct','TIL_grade','stromal_grade']].values
 def calc(x):
  y=rankdata(x,axis=1)
  y-=y.mean(1,keepdims=True)
  y/=np.sqrt((y*y).sum(1,keepdims=True))
  e,s=(y[:,:,0,None]*y[:,:,1:]).sum(1).T
  return np.column_stack([e,s,s-e])
 rng=np.random.default_rng(20261274)
 s=calc(a[None])[0]
 b=np.concatenate([calc(a[rng.integers(0,len(a),size=(200,len(a)))]) for _ in range(50)])
 assert np.isfinite(b).all()
 ll,ul=np.quantile(b,[.025,.975],axis=0)
 return pd.DataFrame(dict(measure=['epithelial','stromal','st_minus_ep'],n=len(a),estimate=s,lower=ll,upper=ul))

if __name__=='__main__':
 c=fetch_catalog()
 b=bio()
 d=pd.read_csv(ROOT/'paired/cache/manual_paired.csv').sort_values('patient_id')
 assert len(d)==d.patient_id.nunique()==392 and d.site.eq('COAD').all()
 f=c.groupby('patient_id').slide.agg(set).to_dict()
 print('GDC',len(b),len(f),'paired counts',pd.Series([len(b[x]) for x in d.patient_id]).value_counts())
 stats={'coad_cases':len(b),'coad_dx_open_files':len(c),'paired_patients':len(d),
        'paired_dx_biospecimen_counts':pd.Series([len(b[x]) for x in d.patient_id]).value_counts().to_dict(),
        'paired_dx_file_counts':pd.Series([len(f.get(x,[])) for x in d.patient_id]).value_counts().to_dict(),
        'paired_discrepant_slide_sets':sum(int(b[x]!=f.get(x,set())) for x in d.patient_id)}
 print(stats)
 assert stats['paired_discrepant_slide_sets']==0
 # Verify that the analysed Saltz DX1 is present in that independent catalogue.
 t=pd.read_excel(ROOT/'prognosis/cache/til.xlsx',usecols=['Slide','ParticipantBarcode'])
 t=t[t.ParticipantBarcode.isin(d.patient_id)]
 assert len(t)==t.ParticipantBarcode.nunique()==len(d)
 assert all(str(s)[:23] in b[x] for x,s in zip(t.ParticipantBarcode,t.Slide))
 stats['paired_saltz_matches']=len(t)
 u=d[d.patient_id.map(lambda p:len(b[p])==1)]
 result=contrasts(u)
 print(result)
 result.to_csv(out/'single_slide.csv',index=False)
 stats['paired_single_dx']=len(u)
 stats['source_sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [CACHE/'files.json',CACHE/'gdc.json']}
 (out/'single_flow.json').write_text(json.dumps(stats,indent=2))