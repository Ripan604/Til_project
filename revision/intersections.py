"""Run from the prepared private research root. Count overlap only."""
from pathlib import Path
import sys,json,itertools
sys.path[:0]=[str(Path(p).resolve())for p in ['upgrade','extension/rna']]
import sources,molecular
import pandas as pd
d=sources.clinical()
rna=molecular.expression()
sets={'Wu':set(sources.read('Wu').key),'Zhang':set(pd.read_csv('replication/cache/overlap.csv').patient_id),'RNA':set(rna.patient_id)}
cases=set(d.index)
counts={' and '.join(g):len(cases.intersection(*(sets[k] for k in g))) for i in [1,2,3] for g in itertools.combinations(sets,i)}
assert [counts[k]for k in sets]==[189,324,391]
counts['RNA rows matched']=sum(rna.patient_id.isin(cases))
counts['RNA participants with multiple rows']=int((rna.loc[rna.patient_id.isin(cases)].groupby('patient_id').size()>1).sum())
print(counts)
Path(__file__).with_name('intersections.json').write_text(json.dumps(counts,indent=2))
