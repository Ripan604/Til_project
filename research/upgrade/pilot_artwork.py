"""Build Fig. S6 and Table S4 from coded outputs. --extract additionally requires local slide data, model files and original pilot environment."""
from pathlib import Path
import csv,json,sys,math
B=Path(__file__).resolve().parent
p=B.parent/'pilot20'
f=B/'results/pilot_example.json'
def rows(name):return list(csv.DictReader((p/'results'/(name+'.csv')).open(encoding='utf-8-sig',newline='')))
def extract():
    sys.path.insert(0,str(p))
    import run20 as a
    a.init_models()
    r=a.inputs()[0]
    fn=a.one(1,r)
    meta,fields,coords,u,h=a.sample(1,fn)
    with a.models.torch.inference_mode():
        seg=a.unet(a.network.tensor(u[:4])).sigmoid().numpy()>=.8
    out=a.models.cells(a.hover,h[:4])
    vals=[]
    for j,(_,inst) in enumerate(out):
        valid=[v for v in inst.values() if a.np.all((a.np.asarray(v['centroid'])>=18)&(a.np.asarray(v['centroid'])<146))]
        points=[[round(float(x)-18,3),round(float(y)-18,3),int(v['type']==2)] for v in valid for x,y in [v['centroid']]]
        pixels=a.np.argwhere(seg[j,96:160,96:160]).tolist()
        vals.append(dict(field=j+1,centroids=points,positive_pixels=pixels))
    f.write_text(json.dumps(vals,separators=(',',':'))+'\n',encoding='ascii')
def draw(out):
    from reportlab.pdfgen.canvas import Canvas
    from reportlab.lib.colors import HexColor
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab import __file__ as rl
    out.mkdir(exist_ok=True,parents=True)
    data=json.loads(f.read_bytes())
    assert len(data)==4
    fields=rows('fields')[:4]
    for j,(z,r) in enumerate(zip(data,fields)):
        assert r['code']=='S01' and int(r['field'])==z['field']==j+1
        assert len(z['centroids'])==int(r['nuclei'])
        assert sum(k for x,y,k in z['centroids'])==int(r['inflammatory'])
        assert len(z['positive_pixels'])==int(r['unet_positive_pixels'])
    for s in ['Vera','VeraBd']:
        pdfmetrics.registerFont(TTFont(s,str(Path(rl).parent/'fonts'/(s+'.ttf'))))
    c=Canvas(str(out/'pilot-cores.pdf'),pagesize=(510,132),invariant=1)
    c.setTitle('Sampling geometry and registered model predictions for the first four fields of slide S01')
    c.setAuthor('Govind Bhatia, Vanshika Miglani and Ripan Konar')
    blue='#17486F';green='#008175';navy='#142D41';gray='#54687A';orange='#B4470E'
    def txt(x,y,s,size=8,bold=False,col=navy,center=False):
        face='VeraBd' if bold else 'Vera'
        w=pdfmetrics.stringWidth(s,face,size)
        if center:x-=w/2
        assert x>=0 and x+w<510,(x,w,s)
        c.setFillColor(HexColor(col));c.setFont(face,size);c.drawString(x,132-y,s)
    def line(x,y,x1,y1,color,sz=.7):
        c.setStrokeColor(HexColor(color));c.setLineWidth(sz);c.line(x,132-y,x1,132-y1)
    def box(x,y,w,fill,stroke=None):
        c.setLineWidth(.65);c.setFillColor(HexColor(fill))
        if stroke:c.setStrokeColor(HexColor(stroke))
        c.rect(x,132-y-w,w,w,fill=1,stroke=int(bool(stroke)))
    def mark(x,y,k):
        c.setStrokeColor(HexColor(orange if k else blue));c.setLineWidth(1.15 if k else .85)
        if k:
            for a,b in [(2.4,2.4),(2.4,-2.4)]:c.line(x-a,132-y-b,x+a,132-y+b)
        else:c.circle(x,132-y,1.8,fill=0,stroke=1)
    txt(1,10,'A   Sampling windows',9,True,blue)
    txt(186,10,'B   Predicted masks and nuclear centroids',9,True,blue)
    line(177,2,177,106,'#B8C9D3')
    for w,col,stroke in [(72,'#ECF1F6',navy),(36,'#B7D6E9',blue),(18,'#80D4C7',green)]:box(39-w/2,55-w/2,w,col,stroke)
    for yy,xx,st,ext in [(27,75,'128 µm field','U-Net input'),(48,57,'64 µm field','HoVer-Net input'),(64,48,'32 µm core','Measurement area')]:
        base={27:27,48:53,64:79}[yy]
        line(xx,yy,78,yy,gray);line(78,yy,87,base-2,gray)
        txt(90,base,st,8.1,True);txt(90,base+10,ext,7.4,False,gray)
    for j,z in enumerate(data):
        left=186+82*j;top=19;w=72
        box(left,top,w,'#F7FAFC','#6F8898')
        c.saveState()
        path=c.beginPath();path.rect(left,132-top-w,w,w)
        c.clipPath(path,stroke=0)
        for y,x in z['positive_pixels']:box(left+x*w/64,top+y*w/64,w/64+.01,'#66CBB8')
        for x,y,k in z['centroids']:mark(left+(x+.5)*w/128,top+(y+.5)*w/128,k)
        c.restoreState()
        txt(left+w/2,103,f"Field {j+1}",8,True,navy,True)
    line(1,111,507,111,'#B8C9D3')
    box(4,119,7,'#66CBB8');txt(16,126,'U-Net lymphocyte nuclear mask',7.9)
    mark(174,122,1);txt(181,126,'HoVer-Net inflammatory',7.9)
    mark(304,122,0);txt(311,126,'Other detections',7.9)
    line(431,122,453.5,122,navy,1.6);txt(459,126,'10 µm (B)',7.9)
    c.showPage();c.save()
    records=rows('slides')
    assert len(records)==20
    body=[]
    for i,z in enumerate(records,1):
        assert z['code']==f'S{i:02}'
        nums=[z['code'],z['til'],z['tumor'],format(float(z['tumour_positive_pct']),'.2f'),format(float(z['source_stromal_inflammatory_mm2']),'.0f'),z['inflammatory'],z['nuclei'],format(float(z['field_inflammatory_mm2']),'.0f'),format(float(z['unet_area_pct']),'.2f')]
        body.append(' & '.join(nums)+r'\\')
    (out/'pilot-rows.tex').write_text('\n'.join(body)+'\n',encoding='ascii')
if __name__=='__main__':
    if '--extract' in sys.argv:extract()
    dest=B/'paper/figures' if (B/'paper').exists() else B/'pilot-output'
    draw(dest)
    print('Four fields and all 20 rows checked against the pilot CSV files.')

