"""Redraw the five new scientific diagrams. Run with Python 3.10+ and reportlab 4.4.10.
Input tables contain aggregate results. See README.md for derivations.
"""
from pathlib import Path
import os, csv, math
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor as C

here=Path(__file__).resolve().parent
out=here.parent/'figures'
out.mkdir(exist_ok=True)
fontpath=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'
R,B='Helvetica','Helvetica-Bold'
if (fontpath/'calibri.ttf').exists():
    R,B='Calibri','Calibri-Bold'
    for n,f in ((R,'calibri.ttf'),(B,'calibrib.ttf')):
        pm.registerFont(TTFont(n,str(fontpath/f)))
navy='#142F45'; slate='#486475'; line='#C3D2DA'; pale='#EAF1F4'
teal='#006E70'; mint='#D9EFED'; rose='#F4E5ED'; plum='#8B386A'
white='#FFFFFF'; deep='#21485F'; sea='#388D89'
def read(name):
    with open(here/name,encoding='utf-8',newline='') as f: return list(csv.DictReader(f))
def start(name,w,h,title):
    global c,H,W
    W,H=w,h
    c=canvas.Canvas(str(out/(name+'.pdf')),pagesize=(w,h),invariant=True)
    c.setTitle(title)
    c.setAuthor('Govind Bhatia, Vanshika Miglani, Ripan Konar')
def finish():
    c.showPage()
    c.save()
def t(x,y,s,size=9,co=navy,b=False,align='l',mx=None):
    s=str(s)
    font=B if b else R
    w=pm.stringWidth(s,font,size)
    if mx and w>mx:
        size*=mx/w
        w=mx
    a=x-w*{'l':0,'c':.5,'r':1}[align]
    assert a>-.2 and a+w<W+.2 and y<H+1,(s,a,w)
    c.setFont(font,size);c.setFillColor(C(co));c.drawString(a,H-y,s)
def lineat(x,y,x1,y1,co=line,wd=.6,dashes=()):
    c.setStrokeColor(C(co));c.setLineWidth(wd);c.setDash(list(dashes));c.line(x,H-y,x1,H-y1);c.setDash([])
def rect(x,y,w,h,col,edge=None,lw=.5):
    c.setFillColor(C(col));c.setStrokeColor(C(edge or col));c.setLineWidth(lw)
    c.rect(x,H-y-h,w,h,stroke=int(edge!=None),fill=1)
def dot(x,y,r,col,edge=None):
    c.setFillColor(C(col));c.setStrokeColor(C(edge or col));c.setLineWidth(.6);c.circle(x,H-y,r,stroke=int(edge!=None),fill=1)
def poly(pts,col):
    p=c.beginPath()
    for i,(x,y) in enumerate(pts): (p.lineTo if i else p.moveTo)(x,H-y)
    p.close();c.setFillColor(C(col));c.drawPath(p,fill=1,stroke=0)
def ar(x,y,x1,y1,co=slate):
    a=math.atan2(y1-y,x1-x)
    lineat(x,y,x1,y1,co,.9)
    poly([(x1,y1)]+[(x1-4.4*math.cos(a+k),y1-4.4*math.sin(a+k)) for k in (.48,-.48)],co)
def label(x,y,w,a,b,col=teal,bg=mint,h=31):
    rect(x,y,w,h,bg);lineat(x,y,x+w,y,col,1.2)
    t(x+w/2,y+h/2-1.5,a,10,col,True,'c',w-8)
    t(x+w/2,y+h/2+10,b,8.65,navy,False,'c',w-8)

def measurement():
    start('assessment',248,147,'Whole-tissue score and compartment-specific grades')
    t(1,10,'A   Patch classification',9.5,teal,True)
    t(131,10,'B   Histologic grading',9.5,plum,True)
    lineat(123,1,123,120)
    mask=['  ...x..  ',' ....xxx. ',' ...x...x.','..x...x...','..xx....x.',' ...x...  ','  .x...   ']
    for i,row in enumerate(mask):
        for j,v in enumerate(row):
            x=5.5+j*10.7; y=18+10.7*i
            if v==' ':continue
            rect(x,y,9.9,9.9,teal if v=='x' else '#D6E4E9')
            if v=='x':
                lineat(x+2.3,y+4.95,x+7.6,y+4.95,white,.9)
                lineat(x+4.95,y+2.3,x+4.95,y+7.6,white,.9)
    rect(7,99,6.5,6.5,teal);t(17,105,'Positive',8.25)
    rect(58,99,6.5,6.5,'#D6E4E9');t(68,105,'Other tissue',8.25)
    t(59,117,'Fraction of positive patches',8.4,teal,True,'c')
    # Conceptual cross-section, with lymphocytes inside and outside the epithelium.
    rect(132,18,114,74,'#F8EDEB')
    for x,y,w in [(144,77,14),(155,69,11),(185,78,12),(208,65,9),(235,79,12),(224,57,9),(164,85,10)]:
        c.saveState();c.translate(x,H-y);c.rotate(24)
        c.setFillColor(C('#C9969A'));c.ellipse(-w/2,-1,w/2,1,stroke=0,fill=1);c.restoreState()
    def base(i):return 49+6*math.sin(i*.60-.3)
    for i in range(10):
        x=132+i*11.4
        poly([(x,18),(x+11.25,18),(x+11.25,base(i+1)),(x,base(i))],['#E3D2E5','#EDDEED'][i%2])
        c.setFillColor(C('#A779A0'));c.ellipse(x+2.5,H-base(i)+4,x+8.9,H-base(i)+17,fill=1,stroke=0)
        lineat(x,base(i),x+11.4,base(i+1),plum,.85)
    for x,y in [(143,32),(178,40),(213,30),(233,33),(148,61),(158,77),(173,65),(185,67),(194,61),(214,76),(223,69),(232,62),(202,86)]:
        dot(x,y,3.7,navy,white);dot(x-1,y-1,.78,'#7092A6')
    dot(136,102,3.25,navy)
    t(143,105,'Lymphocyte',8.25)
    t(189,117,'Two grades per patient',8.4,plum,True,'c')
    lineat(3,123,245,123)
    t(124,138,'Link by patient ID and compare rank correlations',9.6,navy,True,'c',239)
    finish()

def flow():
    start('cohort-selection',516,193,'Construction of the paired and survival cohorts')
    label(2,2,153,'556 whole-tissue scores','Saltz image analysis',deep,pale)
    label(175,2,166,'629 clinical records','TCGA Clinical Data Resource',deep,pale)
    label(361,2,153,'425 with both grades','Grasso pathology data',plum,rose)
    for x in [78.5,258]:lineat(x,33,x,41,slate,.9)
    lineat(78.5,41,258,41,slate,.9);ar(169,41,169,50)
    label(2,51,339,'555 patients with AI scores and clinical data','414 colon and 141 rectal adenocarcinomas',deep,pale)
    ar(342,66,360,66); ar(437.5,33,437.5,50)
    label(361,51,153,'392 paired colon cases','Primary histology analysis',plum,rose)
    ar(78.5,82,78.5,112)
    t(86,101,'141 rectal cases excluded',8.5,slate)
    lineat(437.5,82,437.5,90,slate,.9);lineat(258,90,437.5,90,slate,.9)
    ar(258,90,258,112);ar(437.5,90,437.5,112)
    t(264,104,'68 without a second map',8.4,slate)
    t(445,105,'26 excluded',8.4,slate)
    label(2,113,153,'414 linked colon cases','392 with both grades',deep,pale)
    label(175,113,166,'324 matched colon slides','Comparison of two AI methods',teal,mint)
    label(361,113,153,'366 colon cases','79 deaths',teal,mint)
    ar(437.5,144,437.5,159)
    t(2,164,'Pathology coverage',9.1,deep,True,'l',153)
    t(2,178,'22 lacked a pair of grades',8.4,slate,False,'l',155)
    t(175,164,'Paired comparisons',9.1,teal,True)
    t(175,178,'Four measures on the same 324 slides',8.4,slate,False,'l',165)
    label(361,160,153,'340 with usable MSI status','74 deaths',teal,mint)
    finish()

def cv():
    start('cross-validation',250,148,'Paired internal validation of mortality predictions')
    t(1,10,'A   Five test folds per repeat',9.3,navy,True)
    t(122,10,'B   Two models per split',9.3,navy,True)
    for i in range(5):
        for j in range(5):
            x=4+j*18.4;y=18+i*13.5
            rect(x,y,17.3,12.4,plum if i==j else mint)
            t(x+8.65,y+8.9,'Test' if i==j else 'Fit',7.35,white if i==j else teal,True,'c',15)
    ar(100,51,118,51)
    label(121,18,128,'Clinical factors','and both grades',deep,pale,28)
    label(121,55,128,'Clinical factors','and both grades plus AI',teal,mint,28)
    t(49,97,'10 repetitions',8.7,slate,True,'c')
    lineat(185,84,185,93,slate,.85);lineat(185,93,124,93,slate,.85);ar(124,93,124,104)
    lineat(1,105,249,105)
    t(125,120,'Average 10 held-out risks per patient per model',9.5,navy,True,'c',246)
    t(125,136,'Compare discrimination, calibration, error and net benefit',8.75,slate,False,'c',246)
    finish()


def contrast():
    start('paired-grades',516,157,'Joint grade counts and sensitivity to the coding of grades')
    a=[[int(r[str(j)]) for j in range(4)] for r in read('paired-grades.csv')]
    assert sum(map(sum,a))==392 and sum(a[0][1:])==207
    t(2,10,'A   Paired pathology grades',10.5,navy,True)
    t(111,27,'Stromal grade',9.3,teal,True,'c')
    for j in range(5):
        x=45+j*33
        t(x+16,41,['0','1','2','3','All'][j],8.8,teal if j<4 else slate,True,'c')
    for i,row in enumerate(a):
        y=46+21*i
        t(34,y+13,i,9.2,plum,True,'c')
        for j,n in enumerate(row):
            col=navy if n>100 else teal if n>=50 else '#7BB9B5' if n>=20 else '#C4E2E0' if n>=5 else '#E6F1F1' if n else '#F5F7F9'
            rect(45+j*33,y,32,20,col)
            t(61+j*33,y+13,n,10,white if n>=50 else navy,True,'c')
        t(193,y+13,sum(row),9.1,slate,True,'c')
    c.saveState();c.translate(12,H-88);c.rotate(90);c.setFont(B,9.2);c.setFillColor(C(plum));c.drawCentredString(0,0,'Epithelial grade');c.restoreState()
    lineat(22,133,210,133)
    t(34,146,'All',9,slate,True,'c')
    for j,ct in enumerate([sum(col) for col in zip(*a)]+[392]):t(61+j*33,146,ct,9.2,slate,True,'c')
    lineat(220,2,220,152)
    t(232,10,'B   Effect of merging adjacent grades',10.5,navy,True)
    t(232,30,'Grade scale',9,slate,True)
    t(376,30,'Difference in correlations',8.85,slate,True,'c',115)
    t(513,30,'Estimate (95% CI)',8.85,slate,True,'r')
    X=lambda v:308+(v+.075)/.375*123
    for x in [-.05,0,.1,.2,.3]:
        lineat(X(x),37,X(x),133,slate if x==0 else line,.9 if x==0 else .48)
        t(X(x),146,('%g'%x).replace('-','−'),8.25,slate,False,'c')
    for i,r in enumerate(read('grade-contrast.csv')):
        v,l,u=[float(r[x]) for x in ('estimate','low','high')]
        y=49+i*24
        col=navy if i==0 else teal
        t(232,y+3,['Four grades','Merge 0 and 1','Merge 1 and 2','Merge 2 and 3'][i],9,col,True,'l',68)
        lineat(X(l),y,X(u),y,col,1.35)
        for x in [X(l),X(u)]:lineat(x,y-3,x,y+3,col,1)
        if i==0:poly([(X(v)+dx,y+dy) for dx,dy in [(-4,0),(0,4),(4,0),(0,-4)]],navy)
        else:dot(X(v),y,3.4,teal,white)
        t(514,y+3,(f'{v:.3f} ({l:.3f}, {u:.3f})').replace('-','−'),8.8,navy,False,'r',81)
    finish()

def benefit():
    start('incremental-benefit',516,156,'Change in two-year net benefit after adding the AI score')
    data=read('incremental-benefit.csv')
    c.saveState();c.translate(8,H-75);c.rotate(90);c.setFont(B,8.5);c.setFillColor(C(slate));c.drawCentredString(0,0,'Net benefit change per 100 patients');c.restoreState()
    for i,(cohort,title,cl,bg) in enumerate([('core','A   Core model, 366 patients',deep,'#DAE7F0'),('extended','B   Extended model, 340 patients',teal,'#D1EBE8')]):
        rows=[r for r in data if r['cohort']==cohort]
        assert len(rows)==26
        x0=34+i*251
        t(x0-2,10,title,10,navy,True)
        X=lambda v:x0+(v-5)/25*211
        Y=lambda v:23+(2-v)*23
        for u in [-2,-1,0,1,2]:
            t(x0-6,Y(u)+3,str(u).replace('-','−'),8.4,slate,False,'r')
            lineat(X(5),Y(u),X(30),Y(u),line,.5)
        for u in [5,10,15,20,25,30]:
            t(X(u),128,u,8.4,slate,False,'c')
        xy=lambda key:[(X(float(r['threshold'])*100),Y(100*float(r[key]))) for r in rows]
        poly(xy('lo')+xy('hi')[::-1],bg)
        for k in ['lo','hi']:
            a=xy(k)
            for p,q in zip(a,a[1:]):lineat(*p,*q,cl,.45)
        lineat(X(5),Y(0),X(30),Y(0),slate,.85,(3,2))
        a=xy('nb')
        for p,q in zip(a,a[1:]):lineat(*p,*q,cl,1.5)
        for t0 in a:dot(*t0,1.75,cl,white)
        t(x0+105.5,143,'Two-year risk threshold (%)',9.1,slate,False,'c')
    finish()
if __name__=='__main__':
    measurement()
    flow()
    cv()
    contrast()
    benefit()
