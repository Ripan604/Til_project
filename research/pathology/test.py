"""Checks for matching, count identities, case selection and manuscript data. No downloads."""
from pathlib import Path
import itertools,sys,subprocess,json,csv,tempfile,hashlib
from cells import pairs,counts
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
def test():
    # Small exhaustive check, including empty sets and a trap for nearest-first greedy matching.
    examples=[([[0,0],[.2,0]],[[.1,0],[-.35,0]],.4),([],[],6),([[0,0]],[[6,0]],6)]
    rng=np.random.default_rng(429)
    for _ in range(80):
        examples.append((rng.integers(0,10,(4,2)),rng.integers(0,10,(3,2)),4))
    for p,q,k in examples:
        p=np.array(p).reshape(-1,2);q=np.array(q).reshape(-1,2)
        i,j=pairs(p,q,k)
        dist=np.linalg.norm(p[:,None]-q[None,:],axis=-1)
        opt=(0,0)
        for n in range(1,min(len(p),len(q))+1):
            for u in itertools.combinations(range(len(p)),n):
                for v in itertools.permutations(range(len(q)),n):
                    a=dist[list(u),list(v)]
                    if max(a)<=k:opt=min(opt,(-n,a.sum()))
        np.testing.assert_allclose(opt,[-len(i),dist[i,j].sum()],atol=1e-12)
    a=np.array([[1,1],[1,2],[30,30]])
    t=counts(a,np.array([1,2,2]),a[:2],np.array([3,4]),6)
    assert (t['plasma'],t['no_pair'],t['tp'])==(1,1,0)
    raw=pd.read_csv(P/'results/regions.csv').query('radius==6')
    assert len(raw)==69 and (raw.cores>0).all()
    z=raw.sum()
    tab=pd.read_csv(P/'results/cell_metrics.csv').query('radius==6').set_index('metric')
    assert z.tp+z.plasma+z.gran+z.connective+z.epithelial+z.no_pair==z.inflammatory
    for k,val in dict(lymph_precision=z.tp/z.inflammatory,lymph_recall=z.tp/z.lymph,Dice=2*z.overlap/(z.ut+z.up),bias_pp=100*(z.up-z.ut)/z.pixels).items():
        assert abs(val-tab.loc[k,'estimate'])<1e-12
    assert np.all(tab.low<=tab.estimate) and np.all(tab.estimate<=tab.high)
    d=pd.read_csv(P/'results/grade_changes.csv')
    for _,v in d.groupby('sample'):
        np.testing.assert_allclose(v.gap-v.gap.iloc[0],v.change,atol=1e-12)
        assert v.iloc[0].scheme=='four_codes'
    for row in pd.read_csv(P/'results/selection.csv').itertuples():
        assert row.eligible==row.observed and row.q1<=row.median<=row.q3 and 0<=row.p_greater_with_half_ties<=1
    r=json.loads((P/'robustness/results/full_replay.json').read_bytes())
    assert r['model_fields']==r['counts_matching']==r['unet_matching']==r['accepted']==960
    assert r['positions']==3664 and r['objective_20x']==r['objective_40x']==10
    assert not sum(r[k] for k in ['absolute_count_change','absolute_type2_change','absolute_pixel_change','invalid_centroids','opaque_pixel_failures','mask_instances_without_info'])
    for args in [('cells.py',),('robustness/robustness.py','--pilot',str(P.parent/'pilot20'))]:
        subprocess.run([sys.executable,'-B',str(P/args[0]),*args[1:]],check=True)
    if (P/'history').exists():
        for f in (P/'history').glob('*.commit'):
            content=f.read_bytes()
            def oid(typ,data):
                return hashlib.sha1(typ.encode()+b' '+str(len(data)).encode()+b'\0'+data,usedforsecurity=False).hexdigest()
            assert oid('commit',content).startswith(f.stem)
            tree=f.with_suffix('.tree').read_bytes()
            assert content.startswith(b'tree '+oid('tree',tree).encode()+b'\n')
            fn={'3c80d01':'robustness/PLAN.md','7767e22':'PLAN.md','d339cfa':'SELECTION.md'}[f.stem]
            assert Path(fn).name.encode()+b'\0'+bytes.fromhex(oid('blob',(P/fn).read_bytes())) in tree
        assert len(list((P/'history').glob('*.commit')))==3
    print('PASS. Exhaustive small matching examples, grade changes, selection summaries, image audit and region estimates.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Use Python with assertions enabled')
    test()
