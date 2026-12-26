"""Generate the supplementary cell correspondence figure from measured region counts."""
from pathlib import Path
import argparse,csv
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
P=Path(__file__).resolve().parent
def generate(target):
    rows=list(csv.DictReader((P/'results/cell_metrics.csv').open()))
    c=Canvas(str(target),pagesize=(516,156),invariant=True,pageCompression=1)
    c.setTitle('Correspondence with Lizard DigestPath annotations')
    dark='#14384b';grey='#496579';light='#d2dde1';blue='#136970';orange='#9c4d16'
    def label(x,y,s,size=8,col=dark,bold=False,align='left'):
        c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
        c.setFillColor(HexColor(col))
        {'left':c.drawString,'right':c.drawRightString,'mid':c.drawCentredString}[align](x,y,s)
    def line(x1,y1,x2,y2,col=light,w=.5):
        c.setStrokeColor(HexColor(col));c.setLineWidth(w);c.line(x1,y1,x2,y2)
    label(2,144,'Reference target',9,bold=True)
    label(164,144,'Proportion',9,bold=True)
    label(510,144,'Estimate (95% interval)',9,bold=True,align='right')
    start,end=168,393
    def x(z):return start+(end-start)*z
    for i in range(6):
        xx=x(i/5);line(xx,21,xx,136)
        label(xx,8,f'{i/5:.1f}',8,grey,align='mid')
    for j,(title,key) in enumerate([('Lymphocyte centroids','lymph'),('Broader immune group','immune'),('Lymphocyte pixels','pixel')]):
        y=126-j*40
        line(2,y+11,512,y+11)
        label(2,y-8,title,8.5,dark,True)
        for k,name in enumerate(['precision','recall']):
            yy=y-15*k;co=[blue,orange][k]
            r=next(r for r in rows if r['metric']==key+'_'+name and r['radius']=='6')
            a,b,d=[float(r[t]) for t in ['estimate','low','high']]
            label(114,yy-3,name.title(),8,co,True)
            line(x(b),yy,x(d),yy,co,1.6)
            c.setFillColor(HexColor(co))
            if k:c.rect(x(a)-2.9,yy-2.9,5.8,5.8,stroke=0,fill=1)
            else:c.circle(x(a),yy,3.2,stroke=0,fill=1)
            label(510,yy-3,f'{a:.3f} ({b:.3f} to {d:.3f})',8.5,co,True,'right')
    c.showPage();c.save()
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('target',type=Path)
    generate(a.parse_args().target)

