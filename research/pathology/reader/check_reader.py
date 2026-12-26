"""Validate session images offline and test scoring software with disposable dummy inputs only."""
from pathlib import Path
import base64,json,csv,tempfile,sys,hashlib,re,io
import numpy as np
from PIL import Image
from summarise import read,validate,calculate,FIELDS
sha=lambda x:hashlib.sha256(x).hexdigest()
def main(pack):
    key=pack/'Coordinator_only/Pairing_key.csv'
    byid={r['field_id']:r for r in read(key)}
    assert len(byid)==220
    for line in (key.parent/'Integrity.txt').read_text().splitlines():
        h,k=line.split('  ',1);assert sha((pack/k).read_bytes())==h
    with tempfile.TemporaryDirectory() as temp:
        paths=[]
        for s,n in [('A',100),('B',120)]:
            html=(pack/('Session_'+s)/f'Open_Review_{s}.html').read_text('utf8')
            assert 'https:' not in html and 'http:' not in html and 'TCGA-' not in html
            data=json.loads(re.search(r',items=(\[.*?\]);\n',html)[1])
            assert len(data)==n
            for r in data:
                assert set(r)=={'id','overview','focus'} and byid[r['id']]['session']==s
                for kind,length in [('focus',256),('overview',384)]:
                    with Image.open(io.BytesIO(base64.b64decode(r[kind],validate=True))) as im:
                        assert im.size==(length,length) and im.mode=='RGB'
                        if kind=='focus':assert sha(np.asarray(im).tobytes())==byid[r['id']]['focus_digest']
                        else:im.verify()
            for reader in ['R97','R98','R99']:
                path=Path(temp)/(reader+s+'.csv')
                with path.open('w',newline='') as f:
                    w=csv.writer(f);w.writerow(FIELDS)
                    for r in data:
                        d=byid[r['id']]
                        state=int(d['rank'])%3
                        w.writerow([d['pack'],s,reader,r['id'],'UNCLEAR']+([['NO','BLUR','','','',''],['YES','',0,0,0,'NONE'],['YES','',1,0,0,'UNCLEAR']][state]))
                paths.append(path)
        totals,rows=calculate(*validate(key,paths))
        assert len(totals)==3 and len(rows)==72
        assert all(r[4]==0 for r in rows if r[0] in ['between_readers','within_reader'] and r[2].endswith('difference'))
        assert all(r[4]==1 for r in rows if r[2].endswith('agreement'))
        for subset in [paths[:-1],paths+[paths[-1]]]:
            try:validate(key,subset)
            except AssertionError:pass
            else:raise AssertionError('Missing or duplicate sessions should fail')
    print('PASS. Sessions, hashes, image dimensions, repeat pairing and blinded content checked. Software test only. No reader measurements obtained or saved.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions')
    main(Path(sys.argv[1]))

