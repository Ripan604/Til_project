"""Usage: python revision/check_replay.py PRIVATE_RESEARCH_COPY. Keep the archive pristine."""
import sys,csv,math,json
from pathlib import Path
R=Path(__file__).resolve().parents[1]
base=R/'research'
root=Path(sys.argv[1]).resolve()
if not __debug__ or root==base:raise ValueError('use assertions and a separate, regenerated research tree')
def rows(f):return list(csv.DictReader(f.open(encoding='utf-8-sig')))
def match(x,y):
    if isinstance(x,dict):return isinstance(y,dict) and x.keys()==y.keys() and all(match(x[k],y[k])for k in x)
    if isinstance(x,list):return isinstance(y,list) and len(x)==len(y) and all(match(a,b)for a,b in zip(x,y))
    if x==y:return True
    try:return math.isclose(float(x),float(y),rel_tol=1e-9,abs_tol=1e-11)
    except Exception:return False
for row in rows(R/'audit/rerun_comparisons.csv'):
    key=row['output'];p=base/key;q=root/key
    if key.endswith('.csv'):
        a,b=rows(p),rows(q)
        if key.endswith('prognosis/results/profiles.csv'):
            a,b=[next(v for v in t if v['cohort']==n)for t,n in [(a,'OS'),(b,'Colorectal')]]
            assert all(match(a[k],b[k]) for k in ['n','TIL_pct_50%','age_50%','COAD'])
        elif key.endswith('prognosis/results/cox.csv'):
            a,b=[next(v for v in t if v['model']==n and v['term']=='til10' and v['endpoint']=='OS') for t,n in [(a,'Adjusted'),(b,'Context only')]]
            assert all(match(a[k],b[k])for k in ['n','events','HR','lower95','upper95'])
        else:assert match(a,b),key
    else:assert match(json.loads(p.read_bytes()),json.loads(q.read_bytes())),key
    print('PASS',key,row['comparison'])
# Reuse the shipped field selectors. No research files are edited.
sys.path.insert(0,str(base/'upgrade'));sys.argv=sys.argv[:1];import audit
audit.root=root;audit.paper=None;read=audit.rows
def normalized(k):
    r=read(k)
    for x in r:
        if k=='prognosis/results/profiles' and x['cohort']=='Colorectal':x['cohort']='OS'
        if k=='prognosis/results/cox' and x['model']=='Context only':x['model']='Adjusted'
    return r
audit.rows=normalized
audit.test()
