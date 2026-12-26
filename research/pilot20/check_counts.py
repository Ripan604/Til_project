"""Offline verification and slide-level summary. Requires only Python >=3.10."""
from pathlib import Path
import csv,sys,math,statistics as st,collections,hashlib
B=Path(__file__).resolve().parent
R=B/'results'
def read(k):
    with (R/(k+'.csv')).open(encoding='utf-8-sig',newline='') as f:
        return [{a:(v if a=='code' else v=='True' if v in ['True','False'] else float(v)) for a,v in r.items()} for r in csv.DictReader(f)]
def close(x,y):
    return math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-11)
def describe(d,key):
    v=[r[key] for r in d]
    q1,med,q3=st.quantiles(v,n=4,method='inclusive')
    return dict(measure=key,n=len(v),minimum=min(v),q1=q1,median=med,q3=q3,maximum=max(v))
def check():
    if not __debug__:raise RuntimeError('Enable assertions.')
    if (B/'SHA256SUMS.txt').exists():
        for line in (B/'SHA256SUMS.txt').read_text('utf8').splitlines():
            sig,name=line.split('  ',1)
            assert hashlib.sha256((B/name).read_bytes()).hexdigest()==sig,name
        print('Archive checksums match.')
    assert hashlib.sha256((B/'PLAN.md').read_bytes()).hexdigest()==(B/'PLAN.sha256').read_text().strip()
    maps=read('map_counts')
    assert [z['code'] for z in maps]==[f'S{k:02d}' for k in range(1,21)]
    for r in maps:
        assert 0<=r['til']<=min(r['tumor'],r['lymph']) and 0<r['tumor']<=r['tissue'] and r['lymph']<=r['tissue']
        assert close(100*r['til']/r['tumor'],r['tumour_positive_pct'])
        assert abs(r['tumour_positive_pct']-r['source_pct'])<=.0051
        assert 0<=r['source_stromal_inflammatory_mm2']<float('inf')
    print('20 map records and recomputed tumour percentages agree with the source to rounding precision.')
    if '--maps-only' in sys.argv:return
    by=collections.defaultdict(list)
    for e in read('fields'):by[e['code']].append(e)
    slides=read('slides')
    assert len(slides)==len(by)==20
    for r,m in zip(slides,maps):
        assert {k:r[k] for k in m}==m
        f=by[r['code']]
        assert 0<len(f)==r['accepted']<=48 and r['examined']>=len(f)
        assert r['pass_technical']==int(len(f)>=24)
        assert .1<=r['mpp_x']<=.6 and .1<=r['mpp_y']<=.6 and abs(r['mpp_x']-r['mpp_y'])<.001
        assert r['side_px']==4*round(32/r['mpp_x'])
        assert r['hover_upsampled']==(r['side_px']<512)
        assert [v['field'] for v in f]==list(range(1,len(f)+1))
        area=(r['side_px']*r['mpp_x']/4000)*(r['side_px']*r['mpp_y']/4000)
        for v in f:
            assert .7<=v['coverage']<=1 and .7<=v['core_coverage']<=1
            assert 0<=v['inflammatory']<=v['nuclei']
            assert 0<=v['unet_positive_pixels']<=64**2
            assert close(area,v['area_mm2'])
        for k in ('nuclei','inflammatory'):
            assert r[k]==sum(e[k] for e in f)
        assert close(area*len(f),r['area_mm2'])
        assert close(r['inflammatory']/(area*len(f)),r['field_inflammatory_mm2'])
        assert close(st.mean(e['unet_positive_pixels'] for e in f)*100/(64*64),r['unet_area_pct'])
    summary=[describe(slides,k) for k in ('tumour_positive_pct','source_stromal_inflammatory_mm2','field_inflammatory_mm2','unet_area_pct','area_mm2','accepted')]
    q=R/'summary.csv'
    if '--write' in sys.argv:
        with q.open('w',newline='',encoding='utf8') as f:
            w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
    with q.open(newline='',encoding='utf8') as f:
        saved=list(csv.DictReader(f))
    assert len(saved)==len(summary)
    for m,s in zip(summary,saved):
        assert m['measure']==s['measure'] and all(close(m[k],float(s[k])) for k in m if k!='measure')
        print(f"{m['measure']:36s} median {m['median']:.4f}   Q1 {m['q1']:.4f}   Q3 {m['q3']:.4f}")
    for k in ('accepted','examined','nuclei','inflammatory','area_mm2','hover_upsampled','pass_technical'):
        print(k,sum(d[k] for d in slides))
    print('PASS. Field and slide calculations verified. This does not verify cell identity or clinical accuracy.')
if __name__=='__main__':check()
