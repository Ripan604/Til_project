"""Create the research manuscript and figures from local analysis outputs.
Run from the project root on Windows with Cambria, Georgia and Calibri installed."""
from pathlib import Path
import numpy as np,pandas as pd,json,math,textwrap,os
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.platypus import Paragraph
from PIL import Image
from xml.sax.saxutils import escape
for name,f in dict(Body='cambria.ttc',Bold='cambriab.ttf',Ital='cambriai.ttf',Display='georgia.ttf',Head='georgiab.ttf',UI='calibri.ttf',UB='calibrib.ttf',UII='calibrii.ttf').items():
    fm.registerFont(TTFont(name,os.path.join(os.environ.get("WINDIR","C:/Windows"),"Fonts",f)))
fm.registerFontFamily('Body',normal='Body',bold='Bold',italic='Ital',boldItalic='Bold')
fm.registerFontFamily('UI',normal='UI',bold='UB',italic='UII',boldItalic='UB')
W,H=595.276,841.89
L=44;R=W-L;D=R-L;cw=(D-20)/2
navy='#132b40'; ink='#1b2e3a';grey='#475e6d'; muted='#627683';line='#c4d1d5'; pale='#eff5f5';teal='#006f70';mint='#d6ece9'; plum='#7d3e68';rose='#f4e6ee'; gold='#a45713';cream='#fcf0d9';white='#ffffff';blue='#33598c'
from zipfile import ZipFile
from io import BytesIO
from scipy.ndimage import distance_transform_edt
read=pd.read_csv
pr=Path("prognosis/results")
def C(cl):return HexColor(cl)
def rect(x,y,w,h,col,stroke=None):
    c.setFillColor(C(col));c.setLineWidth(.55);c.setStrokeColor(C(stroke or col));c.rect(x,H-y-h,w,h,fill=1,stroke=int(stroke!=None))
def rule(x,y,u,v,co=line,w=.6,dash=None):
    c.setStrokeColor(C(co));c.setLineWidth(w);c.setDash(dash or []);c.line(x,H-y,u,H-v);c.setDash([])
def dot(x,y,r,co,edge=None,opacity=1):
    c.setFillColor(C(co));c.setFillAlpha(opacity);c.setStrokeColor(C(edge or co));c.setLineWidth(.55);c.circle(x,H-y,r,fill=1,stroke=int(edge!=None))
def path(pts,co,w=1,fill=False,opacity=1):
    p=c.beginPath()
    for i,(x,y) in enumerate(pts):(p.moveTo if not i else p.lineTo)(float(x),H-float(y))
    c.setLineWidth(w);c.setStrokeColor(C(co));c.setFillColor(C(co))
    if fill:
        p.close()
        c.setFillAlpha(opacity)
    c.drawPath(p,stroke=int(not fill),fill=int(fill))
def arrow(x,y,u,v,co=muted):
    a=math.atan2(v-y,u-x);rule(x,y,u,v,co,.95)
    path([(u,v)]+[(u-5*math.cos(a+b),v-5*math.sin(a+b)) for b in [.5,-.5]],co,fill=True)
def tx(x,y,s,sz=10,fo='UI',co=ink,al='l',maxw=None):
    s=str(s)
    w=fm.stringWidth(s,fo,sz)
    if maxw and w>maxw+.2:print('TOO WIDE',page,s,round(w-maxw,1))
    u=x-{'l':0,'c':w*.5,'r':w}[al]
    if u<L-3 or u+w>R+3:print('EDGE',page,s,round(u,1),round(u+w,1))
    c.setFont(fo,sz);c.setFillColor(C(co));c.drawString(u,H-y,s)
def km_plot(y,prefix=''):
    data=read(pr/(prefix+'km.csv'))
    risk=read(pr/(prefix+'risk.csv'))
    a=L+80;b=R-11
    X=lambda u:a+(b-a)*u/5
    Y=lambda v:y+22+(1-v)*171
    tx(L,y+5,'Overall survival (%)',11.25,'UB',navy)
    for i,(co,g) in enumerate([(plum,'Below median'),(teal,'At or above median')]):
        u=R-250+i*121;rule(u,y+2,u+17,y+2,co,2)
        tx(u+22,y+5,g,9.9,'UB',co)
    for t in np.arange(0,1.01,.2):
        rule(a,Y(t),b,Y(t),line,.5);tx(a-7,Y(t)+3,round(t*100),9.3,'UI',grey,'r')
    def pts(z,m):
        v=[(a,Y(z[m].iloc[0]))]
        for k,s in zip(z.days,z[m]):
            u=X(k/365.25)
            if u>b:break
            v.extend([(u,v[-1][1]),(u,Y(s))])
        v.append((b,v[-1][1]))
        return v
    for g,co in [('Below',plum),('At or above',teal)]:
        z=data[data.group==g].copy()
        c.saveState();c.setFillAlpha(.11)
        path(pts(z,'upper95')+pts(z,'lower95')[::-1],co,fill=True,opacity=.15)
        c.restoreState()
    for g,co in [('Below',plum),('At or above',teal)]:
        path(pts(data[data.group==g],'survival'),co,1.55)
    tx(a+12,y+172,'Log-rank P = %.3f'%risk.logrank_p.iloc[0],10.6,'UB',grey)
    for u in range(6):
        tx(X(u),y+207,u,9.5,'UI',grey,'c')
    tx((a+b)/2,y+220,'Years from diagnosis',10,'UI',ink,'c')
    tx(L,y+235,'At risk',9.7,'UB',grey)
    for i,(g,co) in enumerate([('Below',plum),('At or above',teal)]):
        ty=y+249+i*15
        tx(L,ty,g,9.6,'UB',co)
        for _,z in risk[risk.group==g].iterrows():
            tx(X(z.years),ty,z.at_risk,9.6,'UB',co,'c')
    return y+274
def openfig(num,h):
    global c,H,page
    H=h+6;page=num
    dest=Path('upgrade/legacy-output')
    dest.mkdir(exist_ok=True,parents=True)
    c=canvas.Canvas(str(dest/(num+'.pdf')),pagesize=(D+8,H),invariant=True)
    c.setTitle('Lymphocyte assessment in colon cancer | '+num)
    c.setAuthor('Research article')
    c.translate(-L+4,-3)
def finish():
    c.showPage();c.save()
def maps():
    a=read('replication/cache/bands.csv').query('cut==250')
    q=read('replication/cache/overlap.csv').merge(a,on='patient_id',validate='one_to_one').sort_values('restricted')
    z=ZipFile('replication/cache/maps.zip')
    rows=[]
    for i,num in enumerate([80,242]):
        r=q.iloc[num]
        img=np.array(Image.open(BytesIO(z.read(r.path))).convert('RGB'))
        rr,g,b=img.transpose((2,0,1))
        tissue=b!=255; t=(b==0)&(rr==255);lm=g==0
        edge=t&(distance_transform_edt(~(tissue&~t))<=5)
        y,x=np.where(tissue)
        sl=np.s_[y.min():y.max()+1,x.min():x.max()+1]
        for j,(head,mask) in enumerate([('Tumour mask',t),('Distance bands',t),('Positive patches',lm)]):
            xx=L+86+j*143;yy=21+i*112
            if not i:tx(xx+66,11,head,11,'UB',navy,'c')
            colors=np.array([list(bytes.fromhex(col)) for col in ['ffffff','dfe4e7','156369','e29c41','922459']],np.uint8)
            m=tissue.astype(int);m[t]=2
            if j==1:m[edge]=3
            if j==2:m[(t&lm)]=4
            v=colors[m[sl]]
            h,w=v.shape[:2]
            p=min(130/w,104/h)
            c.drawImage(ImageReader(Image.fromarray(v)),xx+66-p*w/2,H-yy-52-p*h/2,w*p,h*p)
            if j==0:
                tx(L,yy+33,'Case '+str(i+1),11,'UB',navy)
                tx(L,yy+50,'Tumour TIL',10.0,'UI',grey)
                tx(L,yy+67,f'{r.restricted:.1f}%',13.1,'UB',teal)
        rows.append([num+1,r.regional,r.restricted,r.edge,r.interior])
    for u,cl,txt in [(0,'#dfe4e7','Non-tumour tissue'),(139,'#156369','Tumour'),(226,'#e29c41','Inner 250 µm band'),(367,'#922459','TIL-positive in tumour')]:
        rect(L+u,251,9,9,cl);tx(L+u+13,259,txt,9.9,'UI',ink)
    print('Example map scores:',rows)
openfig('FigS2',272);km_plot(6);finish()
if Path('replication/cache/maps.zip').exists():
    openfig('Fig4',264);maps();finish()
