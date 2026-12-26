"""Original paired series, locks and deterministic sampling."""
from pathlib import Path
from hashlib import sha256
import os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np, pandas as pd, json
base=Path(__file__).resolve().parent
root=base.parents[1]
out=base/'results';out.mkdir(exist_ok=True)
def digest(file):return sha256(file.read_bytes()).hexdigest()
def get():
    assert (base/'ADDENDUM.sha256').read_text().split()[0]==digest(base/'ADDENDUM.md')
    f=root/'paired/cache/manual_paired.csv'
    assert digest(f)=='3549b74a83b49c86ab6497455a297e27f50446defef312e85efd8b2494f55a1f'
    d=pd.read_csv(f).sort_values('patient_id').set_index('patient_id')
    assert d.index.nunique()==len(d)==392 and d['TIL_pct'].nunique()==392
    assert d[['TIL_grade','stromal_grade']].isin(range(4)).all().all()
    return d
def rng(seed,index=0):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed,spawn_key=(index,))))
def folds():
    a=rng(25122603).permutation(391)%5
    return a
def dump(name,rec):
    (out/name).write_text(json.dumps(rec,indent=2,allow_nan=False),encoding='utf8')
if __name__=='__main__':
    dump('folds.json',{'indexed_by':'sorted paired RNA participants, 0-based','folds':folds().tolist()})
