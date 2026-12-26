"""Verify dated plan bundles and later Git records locally with Python 3.10 + Git."""
from pathlib import Path
import csv,hashlib,tempfile,subprocess,sys
here=Path(__file__).resolve().parent
u=here.parent/'research/upgrade'
def git(p,*args,data=None):
    return subprocess.run(['git','-C',str(p),*args],check=True,input=data,stdout=subprocess.PIPE).stdout
def hashgit(t,data):
    return git(here,'hash-object','-t',t,'--stdin',data=data).decode().strip()
def entries(tree):
    found={}
    while tree:
        label,tree=tree.split(b'\0',1)
        found[label.split(b' ',1)[1].decode()]=tree[:20].hex()
        tree=tree[20:]
    return found
if not __debug__:raise SystemExit('Enable assertions')
with tempfile.TemporaryDirectory() as td:
    td=Path(td)
    for name,head in [('phase0','65932f3'),('analysis','6b71c17')]:
        p=td/name
        git(td,'clone','--quiet','--no-checkout','-b','plan',str(here/(name+'.bundle')),str(p))
        git(p,'fsck','--full')
        parent=git(p,'rev-parse','HEAD').decode().strip()
        assert parent.startswith(head)
        plan=git(p,'show','HEAD:ANALYSIS_PLAN.md')
        assert hashlib.sha256(plan).hexdigest()=='5cf0cd33cc87fc10c6158a16b1ab7519febfee1456b3c8ab137dc7dc17be31eb'
        assert (u/'ANALYSIS_PLAN.md').read_bytes()==plan
        print(git(p,'log','--reverse','--format=%h %cI %s').decode().strip())
    for alias,filename in [('28e877f','ADDENDUM.md'),('6ab3808','survival/ADDENDUM.md'),('5943294','imaging/ADDENDUM.md'),('a6bc3aa','structure/ADDENDUM.md'),('6b71c17','imaging/FINNISH_LOCK.md')]:
        assert git(p,'show',alias+':'+filename)==(u/filename).read_bytes()
    for key in ['15e6ec5','c8f5131','2ced6b6','5cfd7c6','c47805f','9fbe2a7']:
        raw=(here/(key+'.commit')).read_bytes()
        tree=(here/(key+'.tree')).read_bytes()
        assert ('parent '+parent+'\n').encode() in raw
        assert raw.startswith(('tree '+hashgit('tree',tree)+'\n').encode())
        parent=hashgit('commit',raw)
        assert parent.startswith(key)
        root=entries(tree)
        if key in ['5cfd7c6','c47805f','9fbe2a7']:
            assert root['REVIEW_EXTENSIONS.md']==hashgit('blob',(u/'REVIEW_EXTENSIONS.md').read_bytes())
            branch=(here/(key+'.structure')).read_bytes()
            stats=(here/(key+'.statresults')).read_bytes()
            assert hashgit('tree',branch)==root['structure']
            assert hashgit('tree',stats)==entries(branch)['results']
            for name in ['common_scale.csv','negative_scenario.csv']:
                if key in ['c47805f','9fbe2a7']:
                    assert entries(stats)[name]==hashgit('blob',(u/'structure/results'/name).read_bytes())
                else:assert name not in entries(stats)
        else:assert 'REVIEW_EXTENSIONS.md' not in root
        if key=='15e6ec5':assert 'REVIEW_CHECKS.md' not in root
        else:assert root['REVIEW_CHECKS.md']==hashgit('blob',(u/'REVIEW_CHECKS.md').read_bytes())
        results=(here/(key+'.results')).read_bytes()
        assert hashgit('tree',results)==root['results']
        result_files=entries(results)
        if key=='9fbe2a7':assert result_files['pilot_example.json']==hashgit('blob',(u/'results/pilot_example.json').read_bytes())
        for fn in ['msi_margins.csv','phenotype_grade_difference.csv']:
            if key in ['2ced6b6','5cfd7c6','c47805f','9fbe2a7']:
                assert result_files[fn]==hashgit('blob',(u/'results'/fn).read_bytes())
            else:assert fn not in result_files
        print(parent,raw.split(b'\n\n')[1].splitlines()[0].decode())
with (here/'output_times.csv').open(encoding='utf8',newline='') as f:
    for r in csv.DictReader(f):
        assert hashlib.sha256((u/r['file']).read_bytes()).hexdigest()==r['sha256'],r['file']
print('PASS. Git object identities, local sequence, plans and selected result digests agree.')
print('Local unsigned dates cannot prove execution order or public preregistration.')

