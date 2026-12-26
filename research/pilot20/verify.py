"""Verify calculations, history and supplied aggregate files offline (Python 3.10+)."""
from pathlib import Path
import csv,hashlib,sys,subprocess
from datetime import datetime,timezone,timedelta
from overlap import table

BASE=Path(__file__).resolve().parent
H=BASE/'history'
PLAN='b8de614e2ec7b048c6b8a11727b7259e54fbfcb8'
RESULTS='f654754693e038422165e09eb26ec694ba2c70e1'

def git_identity(kind,data):
    # Byte-for-byte repository object check. No Git client needed.
    prefix=(kind+' '+str(len(data))).encode()+b'\0'
    return hashlib.sha1(prefix+data,usedforsecurity=False).hexdigest()
def tree_names(data):
    entries={}
    while data:
        part,data=data.split(b'\0',1)
        name=part.split(b' ',1)[1].decode()
        entries[name]=data[:20].hex()
        data=data[20:]
    return entries
def history():
    for revision,parent,when in [(PLAN,None,'2026-12-26T13:58:12+05:30'),(RESULTS,PLAN,'2026-12-26T14:32:45+05:30')]:
        base=revision[:7]
        commit=(H/(base+'.commit')).read_bytes()
        tree=(H/(base+'.tree')).read_bytes()
        assert git_identity('commit',commit)==revision
        headers=commit.split(b'\n\n',1)[0].decode().splitlines()
        assert headers[0]=='tree '+git_identity('tree',tree)
        assert [s[7:] for s in headers if s.startswith('parent ')]==([parent] if parent else [])
        entry=next(s for s in headers if s.startswith('committer '))
        _,stamp,offset=entry.rsplit(' ',2)
        assert offset=='+0530'
        assert datetime.fromtimestamp(int(stamp),timezone(timedelta(hours=5,minutes=30))).isoformat()==when
        names=tree_names(tree)
        assert names['PLAN.md']==git_identity('blob',(BASE/'PLAN.md').read_bytes())
        assert names['PLAN.sha256']==git_identity('blob',(BASE/'PLAN.sha256').read_bytes().replace(b'\r\n',b'\n'))
        if parent is None:
            assert 'results' not in names
        else:
            for filename in ('run20.py','source20.py','check_sources.py','frame.sha256','requirements.txt','review_local.py','DEVIATIONS.md','SOURCES.md','verify.py'):
                actual='check_counts.py' if filename=='verify.py' else filename
                assert names[filename]==git_identity('blob',(BASE/actual).read_bytes()),filename
            stats=(H/(base+'.results')).read_bytes()
            assert git_identity('tree',stats)==names['results']
            files=tree_names(stats)
            for filename in ('fields.csv','map_counts.csv','summary.csv'):
                assert files[filename]==git_identity('blob',(BASE/'results'/filename).read_bytes()),filename
        print(revision,when)
    print('PASS. Local plan, commit sequence, original scripts and three original result tables match. The public slide summary omits source image dimensions and is checked separately.')

def run():
    if not __debug__:raise SystemExit('Use Python with assertions enabled.')
    if len(sys.argv)>1:raise SystemExit('Use verify.py without arguments. For a new analysis use check_counts.py --write in a separate working copy.')
    history()
    if (BASE/'network_1800.pt').is_file():
        assert hashlib.sha256((BASE/'network_1800.pt').read_bytes()).hexdigest()=='5eb8be80f752c6a5d4ecff1a08ee7df808234a973f5fecafad73d4d5fd0c32e7'
    for row in (BASE/'PILOT_SHA256.txt').read_text('utf8').splitlines():
        signature,filename=row.split('  ',1)
        assert hashlib.sha256((BASE/filename).read_bytes()).hexdigest()==signature,filename
    subprocess.run([sys.executable,'-B',str(BASE/'check_counts.py')],check=True)
    summary=table(BASE/'results/overlap.csv')
    assert len(summary)==1
    assert {k:int(v) for k,v in summary[0].items()}==dict(n_primary=392,n_field_pilot=12,n_technical=20,shared_primary_patients=17,shared_field_slides=5)
    print('PASS. Supplied overlap summary matches the reported counts. Recomputing linkage requires the original local caches and overlap.py.')
if __name__=='__main__':run()
