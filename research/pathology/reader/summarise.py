"""Local coordinator analysis. Supply only final data exports. No reader identities, no ground truth."""
from pathlib import Path
import argparse,csv,itertools,re,collections,json,math
import numpy as np
R=Path(__file__).resolve().parent
FIELDS='pack session reader field_id context grade reason lymphocytes other_inflammatory uncertain location'.split()
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f);data=list(reader)
        if not data or any(None in row or None in row.values() for row in data):raise ValueError('Empty or malformed file')
        return data
def validate(key,files):
    keys=read(key)
    byid={r['field_id']:r for r in keys}
    assert len(keys)==len(byid)==220 and len({r['pack'] for r in keys})==1
    first={r['focus_digest']:r for r in keys if r['repeat']=='0'}
    assert len(first)==200
    assert all(r['focus_digest'] in first for r in keys)
    assert collections.Counter(r['rank'] for r in first.values())=={str(i):10 for i in range(1,21)}
    reps=[r for r in keys if r['repeat']=='1']
    assert collections.Counter(r['rank'] for r in reps)=={str(i):1 for i in range(1,21)}
    for r in reps:
        a=first[r['focus_digest']]
        assert r['session']=='B' and a['session']=='A' and all(a[k]==r[k] for k in ['rank','field_index','mm2','model_inflammatory'])
    cases={}
    for file in files:
        d=read(file)
        assert list(d[0])==FIELDS
        who=d[0]['reader']; s=d[0]['session']
        assert re.fullmatch(r'R(0[1-9]|[1-9]\d)',who) and s in ['A','B']
        assert len(d)=={'A':100,'B':120}[s]
        assert {row['field_id'] for row in d}=={k for k,r in byid.items() if r['session']==s}
        for row in d:
            rid=row['field_id']; link=byid[rid]
            assert row['pack']==link['pack'] and row['reader']==who and row['session']==s
            assert row['context'] in ['EP','ST','MIX','OTHER','UNCLEAR']
            if row['grade']=='NO':
                assert row['reason'] in ['BLUR','STAIN','DAMAGE','DEBRIS','EMPTY','OTHER']
                assert all(row[k]=='' for k in FIELDS[-4:])
            else:
                assert row['grade']=='YES' and not row['reason']
                assert all(re.fullmatch('[0-9]{1,3}',row[k]) for k in FIELDS[7:10])
                L,O,U=(int(row[k]) for k in FIELDS[7:10]);assert L+O+U<=500
                assert row['location'] in (['EP','ST','BOTH','OTHER','UNCLEAR'] if L else ['NONE'])
                row.update(L=L,broad=L+O,U=U)
            row.update(slide=int(link['rank']),model=int(link['model_inflammatory']))
            person=cases.setdefault(who,{})
            assert rid not in person
            person[rid]=row
    assert cases and all(len(d)==220 for d in cases.values()),'Supply A and B once per reader'
    return cases,first,reps
def calculate(cases,first,reps):
    rows=[]; rng=np.random.default_rng(26122647)
    # 20 equally sampled slides, ten unique fields and one delayed repeat per slide.
    weights=rng.multinomial(20,[.05]*20,size=10000);weights=np.vstack([np.ones((1,20)),weights])
    def report(kind,who,var,n,x):
        if n==0:
            rows.append([kind,who,var,n,'NA','NA','NA',0]);return
        values=x[1:][np.isfinite(x[1:])]
        lo,hi=np.quantile(values,[.025,.975]) if len(values)>=9500 else ['NA','NA']
        rows.append([kind,who,var,n,x[0] if np.isfinite(x[0]) else 'NA',lo,hi,len(values)])
    def metric(kind,who,var,arr,categorical=False):
        n=len(arr)
        if not n:
            for name in (('agreement','kappa') if categorical else ('bias','mean_abs_difference')):
                report(kind,who,var+'_'+name,n,None)
            return
        sl,x,y=zip(*arr);sl=np.array(sl)-1
        def add(v):return weights@np.bincount(sl,weights=v,minlength=20)
        def divide(a,b):return np.divide(a,b,out=np.full(len(a),np.nan),where=b>1e-12)
        denom=add(np.ones(n))
        x=np.array(x);y=np.array(y)
        if categorical:
            observed=divide(add(x==y),denom)
            expected=divide(sum(add(x==v)*add(y==v) for v in set(x)|set(y)),denom**2)
            report(kind,who,var+'_agreement',n,observed)
            report(kind,who,var+'_kappa',n,divide(observed-expected,1-expected))
        else:
            report(kind,who,var+'_bias',n,divide(add(x-y),denom))
            report(kind,who,var+'_mean_abs_difference',n,divide(add(np.abs(x-y)),denom))
    def compare(kind,who,pairs):
        for var in ['grade','context','L','broad','location']:
            a=[(x['slide'],x[var],y[var]) for x,y in pairs if var in x and var in y and (var!='location' or min(x.get('L',0),y.get('L',0))>0)]
            metric(kind,who,var,a,var not in ['L','broad'])
    ids=[v['field_id'] for v in first.values()]
    totals={}
    for name,d in sorted(cases.items()):
        sub=[d[j] for j in ids];valid=[r for r in sub if r['grade']=='YES']
        totals[name]={'unique':len(sub),'countable':len(valid),'ungradable_reasons':dict(collections.Counter(r['reason'] for r in sub if r['grade']=='NO')),
                'contexts':dict(collections.Counter(r['context'] for r in sub)),'uncertain_candidates':sum(r['U'] for r in valid)}
        compare('within_reader',name,[(d[r['field_id']],d[first[r['focus_digest']]['field_id']]) for r in reps])
        for var in ['broad','L']:
            metric('model_minus_reader',name,var,[(r['slide'],r['model'],r[var]) for r in valid])
    for a,b in itertools.combinations(sorted(cases),2):
        compare('between_readers',a+'-'+b,[(cases[a][i],cases[b][i]) for i in ids])
    return totals,rows
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('csv',type=Path,nargs='+')
    p.add_argument('--key',type=Path,default=R/'Pairing_key.csv')
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    totals,rows=calculate(*validate(a.key,a.csv))
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/'denominators.json').write_text(json.dumps(totals,indent=2),encoding='utf8')
    with (a.out/'agreement.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['comparison','reader_codes','quantity','paired_fields','estimate','p025','p975','valid_resamples'])
        w.writerows(rows)
    print('Completed',len(totals),'readers. Interpret as exploratory field agreement only.')

