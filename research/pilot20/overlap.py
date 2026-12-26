"""Recheck overlap from the private local caches of the three analyses.

Run python overlap.py --research <research-root>. No patient or slide ID
is printed, saved or distributed. The CSV output is aggregate only.
"""
from pathlib import Path
import argparse
import collections
import csv
import hashlib
import io
import json

B = Path(__file__).resolve().parent
def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def source_summary(root):
    primary=table(root/'paired/cache/manual_paired.csv')
    grade_ids={r['patient_id'] for r in primary}
    assert len(grade_ids)==len(primary)==392 and all(len(s)==12 for s in grade_ids)
    technical=json.loads((root/'pilot20/cache/local_only.json').read_bytes())
    mark=hashlib.sha256('\n'.join(r['md5sum'] for r in technical).encode()).hexdigest()
    assert mark==(B/'frame.sha256').read_text().strip()
    assert all(r['access']=='open' and Path(r['file_name']).stem.lower()==Path(r['map']).stem.lower() for r in technical)
    images={Path(r['file_name']).stem.lower():r for r in technical}
    cohort={r['file_name'][:12] for r in technical}
    assert len(images)==len(cohort)==len(technical)==20
    # Only retain earlier slides that actually contributed both classes of fields.
    old=root/'extension/slides/cache'
    pairs=table(old/'pairs.csv')
    fields=table(root/'extension/vision/cache/fields.csv')
    counts=collections.Counter((r['sample'],int(r['positive'])) for r in fields)
    selected={h for h,v in counts}
    assert len(fields)==288 and len(selected)==12
    assert all(counts[h,v]==12 for h in selected for v in (0,1))
    codes={hashlib.sha256(p['slide'].encode()).hexdigest()[:24]:Path(p['slide']).stem for p in pairs}
    assert selected.issubset(codes)
    stems={codes[h] for h in selected}
    assert len(stems)==12 and {s[:12] for s in stems}.issubset(grade_ids)
    catalogue=json.loads((old/'files.json').read_bytes())['data']['hits']
    prior={}
    for row in catalogue:
        s=Path(row['file_name']).stem
        if s.split('.')[0] in stems:
            assert row['access']=='open' and s.lower() not in prior
            prior[s.lower()]=row
    assert len(prior)==len(stems)
    common=images.keys() & prior.keys()
    # Match on the complete scan identifier, including the UUID, not patient alone.
    for s in common:
        assert all(prior[s][k]==images[s][k] for k in ('id','md5sum','file_size'))
    return dict(n_primary=len(grade_ids),n_field_pilot=len(prior),n_technical=len(images),
                shared_primary_patients=len(grade_ids & cohort),shared_field_slides=len(common))

def canonical(row):
    f=io.StringIO(newline='')
    writer=csv.DictWriter(f,fieldnames=list(row))
    writer.writeheader()
    writer.writerow(row)
    return f.getvalue().encode('ascii')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Use Python with assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--research',type=Path,default=B.parent)
    p.add_argument('--save',type=Path,help='Optional, distinct aggregate CSV for the analyst.')
    args=p.parse_args()
    row=source_summary(args.research)
    value=canonical(row)
    if args.save is not None:
        with args.save.open('xb') as fp:fp.write(value)
    else:
        assert value==(B/'results/overlap.csv').read_bytes()
    print('Overlap recomputed from the original local caches.')
    print(value.decode().strip())
