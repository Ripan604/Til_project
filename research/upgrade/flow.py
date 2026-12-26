"""Verify intersections. Only anonymous totals are exported."""
from sources import *
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
def extract():
    d=clinical()
    cohort=pd.read_csv(BASE/'prognosis/results/flow.csv').set_index('cohort')
    graded=json.loads((BASE/'paired/results/manual_summary.json').read_bytes())
    record={'AI':int(cohort.loc['Saltz S1','n']),'clinical':int(cohort.loc['Linked','n']),
            'COAD':int(cohort.loc['Linked','COAD']),'grades':int(graded['n_grades']),'paired':len(d)}
    assert list(record.values())==[556,555,414,425,392]
    h=pd.read_csv(OUT/'human_linkage.csv').set_index('source')
    record.update({'phenotype':int(h.loc['Wu','matched']),'area':int(h.loc['TSR22','matched']),'expression':int(pd.read_csv(OUT/'rna_gap.csv').n.min()),'AI2':int(pd.read_csv(OUT/'alternate_gap.csv').n.min())})
    for code,k in [('core',False),('extended',True)]:
        s=d[d.OS_days.gt(0)].dropna(subset=['stage','OS','age','sex','TIL_pct','TIL_grade','stromal_grade'])
        if k:s=s[s.MSI.isin(['MSS','MSI-H','MSI-H/POLE'])].dropna(subset=['differentiation'])
        record[code]=len(s)
        a=int(sum((s.OS==1)&(s.OS_days<=730.5)));b=int(sum(s.OS_days>730.5))
        record[code+'_risk']=[a,b,len(s)-a-b]
        record[code+'_events']=int(s.OS.sum())
        record[code+'_age']=s.age.quantile([.25,.50,.75]).tolist()
        record[code+'_sex']=int(s.sex.eq('MALE').sum())
        record[code+'_stage']=[int((s.stage==k).sum()) for k in ['I','II','III','IV']]
        record[code+'_score']=s.TIL_pct.quantile([.25,.50,.75]).tolist()
    assert (record['paired'],record['core'],record['extended'])==(392,366,340)
    (OUT/'flow.json').write_text(json.dumps(record,indent=2))
def draw():
    (U/'paper/figures').mkdir(parents=True,exist_ok=True)
    d=json.loads((OUT/'flow.json').read_bytes())
    plt.rcParams.update({'font.size':8.4,'pdf.fonttype':42,'font.family':'DejaVu Sans'})
    fig=plt.figure(figsize=(7.14,2.63))
    a=fig.add_axes([0,0,1,1],xlim=(0,7.14),ylim=(0,2.63));a.axis('off')
    navy,teal,muted='#1c3c52','#006e68','#627e8c'
    def box(x,y,w,l1,l2,strong=False):
        c,fg=(teal,'white') if strong else ('#eef4f6',navy)
        a.add_patch(FancyBboxPatch((x-w/2,y-.244),w,.488,boxstyle='round,pad=0.006,rounding_size=.042',fc=c,ec='none'))
        a.text(x,y+.084,l1,ha='center',va='center',weight='bold',color=fg)
        a.text(x,y-.092,l2,ha='center',va='center',color=fg,fontsize=8.1)
    def line(xs,ys):a.plot(xs,ys,c=muted,lw=1.05,zorder=-1)
    def arrow(x,y,xx,yy):a.annotate('',(xx,yy),(x,y),arrowprops=dict(arrowstyle='-|>',shrinkA=0,shrinkB=0,color=muted,lw=1))
    for x,lab,sub in [(.885,'556 colorectal scores','555 linked to clinical data'),(3.57,'414 colon cases','141 rectal cases set aside'),(6.255,'425 graded patients','33 outside linked series')]:box(x,2.32,1.73,lab,sub)
    arrow(1.78,2.32,2.68,2.32);line([6.25,6.25,4.22],[2.06,1.824,1.824])
    arrow(3.57,2.058,3.57,1.615);arrow(4.22,1.824,4.22,1.615)
    a.text(3.45,1.82,'22 without both grades',color=muted,ha='right',va='center',fontsize=8)
    box(3.57,1.35,2.6,'392 paired colon cases','Primary comparison of grades',True)
    for i,(name,key) in enumerate([('Matched AI slides','AI2'),('Bulk RNA','expression'),('Immune phenotype','phenotype'),('Survival','core')]):
        x=.881+i*1.79
        line([3.57,3.57,x],[1.092,.862,.862]);arrow(x,.862,x,.562)
        box(x,.29,1.665,name,str(d[key])+('  •  340 extended' if i==3 else ' patients'))
    fig.savefig(U/'paper/figures/cohorts.pdf',metadata={'CreationDate':None})
if __name__=='__main__':
    if (BASE/'paired/cache/manual_paired.csv').exists():extract()
    draw()
