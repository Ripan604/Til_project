"""Build a blinded pack entirely from the restricted local cache. No downloads."""
from pathlib import Path
import argparse,base64,csv,hashlib,io,json,random,secrets,sys
import cv2
import numpy as np
from PIL import Image
here=Path(__file__).resolve().parent
def sha(blob):return hashlib.sha256(blob).hexdigest()
def table(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def encode(im):
    b=io.BytesIO()
    Image.fromarray(im).save(b,format='PNG',compress_level=2)
    return base64.b64encode(b.getvalue()).decode('ascii')
def check_md5(path,digest):
    h=hashlib.md5()
    with path.open('rb') as f:
        for data in iter(lambda:f.read(1<<20),b''):h.update(data)
    if h.hexdigest()!=digest:raise ValueError('Source checksum mismatch.')
def resize(im,w):
    return cv2.resize(im,(w,w),interpolation=cv2.INTER_AREA if len(im)>=w else cv2.INTER_LINEAR)
def make(root,out,seed):
    import shutil
    if not __debug__:raise RuntimeError('Use Python with assertions enabled.')
    sys.path.insert(0,str(root/'extension/vision/cache/packages'))
    import openslide
    if out.exists() and any(out.iterdir()):raise FileExistsError('Choose a fresh output directory. Keep existing ratings and keys intact.')
    out.mkdir(parents=True,exist_ok=True)
    private=out/'Coordinator_only';private.mkdir()
    (private/'seed.txt').write_text(seed,encoding='ascii')
    tag=sha(seed.encode())[:12].upper()
    rng=random.Random(seed)
    c=root/'pilot20/cache'; data=root/'pilot20/results'
    meta=json.loads((c/'local_only.json').read_bytes())
    assert len(meta)==len(set(x['file_name'][:12] for x in meta))==20
    assert sha('\n'.join(r['md5sum'] for r in meta).encode())==(root/'pilot20/frame.sha256').read_text().strip()
    slides={r['code']:r for r in table(data/'slides.csv')}
    fields={(r['code'],int(r['field'])):r for r in table(data/'fields.csv')}
    assert len(slides)==20 and len(fields)==960
    sessions={'A':[],'B':[]};key=[];checked=0
    for k,z in enumerate(meta,1):
        code=f'S{k:02}'
        f=root/'extension/slides/cache'/(z['file_name'].split('.')[0]+'.svs')
        if not f.is_file():f=c/(code+'.svs')
        assert f.stat().st_size==z['file_size']
        check_md5(f,z['md5sum'])
        p=slides[code]
        assert int(p['accepted'])==48
        side=int(p['side_px'])
        with np.load(c/f'view{k:02}.npz',allow_pickle=False) as d:xy=d['xy'];original=d['vis']
        assert xy.shape==(48,2) and original.shape==(4,256,512,3)
        order=rng.sample(range(48),10);repeat=rng.choice(order[:5])
        with openslide.OpenSlide(str(f)) as slide:
            if "width" in p:assert tuple(slide.dimensions)==(int(p['width']),int(p['height']))
            assert all(abs(float(slide.properties['openslide.mpp-'+s])-float(p['mpp_'+s]))<1e-8 for s in ['x','y'])
            for i in list(dict.fromkeys([0,1,2,3]+order)):
                x,y=map(int,xy[i]);a=side//4
                n=np.asarray(slide.read_region((x+a,y+a),0,(2*a,2*a)).convert('RGB'))
                centre=resize(n,256)
                if i<4:
                    assert np.array_equal(centre,original[i,:,:256]),'Cached crop disagrees with the raw WSI'
                    checked+=1
                    centre=original[i,:,:256]
                if i not in order:continue
                x0=x-3*side//2;y0=y-3*side//2
                # Missing context at image edges stays neutral grey. The central field is intact.
                rgb=slide.read_region((x0,y0),0,(4*side,4*side))
                context=Image.new('RGB',rgb.size,(210,218,220))
                context.paste(rgb,mask=rgb.getchannel('A'))
                wider=resize(np.asarray(context),384)
                frow=fields[code,i+1]
                assert abs(float(frow['area_mm2'])-a*a*float(p['mpp_x'])*float(p['mpp_y'])/1e6)<1e-12
                tile={'overview':encode(wider),'focus':encode(centre)}
                first='A' if i in order[:5] else 'B'
                for session in ([first,'B'] if i==repeat else [first]):
                    uid='F'+format(rng.getrandbits(48),'012X')
                    sessions[session].append(dict(tile,id=uid))
                    key.append([tag,session,uid,k,i+1,int(first!=session),frow['area_mm2'],frow['inflammatory'],sha(centre.tobytes())])
        print(f'Extracted {k}/20 slides',flush=True)
    assert checked==80 and len({r[2] for r in key})==220
    assert len({r[-1] for r in key})==200
    with (private/'Pairing_key.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(['pack','session','field_id','rank','field_index','repeat','mm2','model_inflammatory','focus_digest']);w.writerows(key)
    template=(here/'viewer.html').read_text('utf8')
    files=[]
    for s,n in [('A',100),('B',120)]:
        entries=sessions[s];rng.shuffle(entries)
        assert len(entries)==n
        page=template.replace('__DATA__',json.dumps(entries,separators=(',',':'))).replace('__PACK__',tag).replace('__SESSION__',s)
        assert 'TCGA-' not in page and 'https:' not in page and 'http:' not in page
        compartment=out/('Session_'+s);compartment.mkdir()
        reader=compartment/f'Open_Review_{s}.html'
        reader.write_bytes(page.encode('utf8'));files.append(reader)
        shutil.copyfile(here/'Reader_guide.txt',compartment/'Reader_guide.txt')
    shutil.copyfile(here/'Protocol.md',private/'Protocol.md')
    shutil.copyfile(here/'summarise.py',private/'summarise.py')
    shutil.copyfile(here/'Start_here.txt',out/'Start_here.txt')
    manifest=[f'{sha(p.read_bytes())}  {p.relative_to(out).as_posix()}' for p in [*files,private/'Pairing_key.csv']]
    (private/'Integrity.txt').write_text('\n'.join(manifest)+'\n',encoding='utf8')
    print('Verified 20 source checksums, all 80 old raw crops and 200 unique field images. Pack',tag)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,default=Path.cwd())
    parser.add_argument('--out',type=Path,default=Path('outputs/local_reader_review'))
    parser.add_argument('--seed-file',type=Path,help='Private seed for a repeat build')
    args=parser.parse_args()
    seed=args.seed_file.read_text().strip() if args.seed_file else secrets.token_hex(24)
    make(args.root.resolve(),args.out.resolve(),seed)

