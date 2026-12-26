"""Reconstruct selection effects from the original sources, with no identifier exports."""
from pathlib import Path
import pandas as pd,numpy as np,hashlib,json,sys,zipfile
from scipy.stats import rankdata
P=Path(__file__).resolve().parent
B=P.parent
C=B/'pilot20/cache'
def main():
    assert hashlib.sha256((C/'tcga_metadata.xlsx').read_bytes()).hexdigest()=='2f57b10d9ddfa57c68f3042d8e1b1cef52a04d77c72e5fb5ff5842e32c3fbfdd'
    with zipfile.ZipFile(C/'maps.zip') as z:
        stems={Path(k).stem.lower() for k in z.namelist() if '/tumor_til_map/' in k and 'MACOSX' not in k and k.endswith('.png')}
    g=json.loads((C/'gdc.json').read_bytes())['data']
    rows=[v for v in g['hits'] if v['access']=='open' and Path(v['file_name']).stem.lower() in stems and v['file_name'].lower()[12:23]=='-01z-00-dx1']
    rows.sort(key=lambda r:(r['file_size'],r['file_name']))
    ids=[r['file_name'][:12] for r in rows]
    assert len(set(ids))==len(ids)==len(stems)==347
    assert hashlib.sha256('\n'.join(x['md5sum'] for x in rows[:20]).encode()).hexdigest()==(C.parent/'frame.sha256').read_text().strip()
    d=pd.read_excel(C/'tcga_metadata.xlsx').set_index('caseid',verify_integrity=True).loc[ids]
    assert (d.tumor>0).all()
    d['tumour_positive_pct']=100*d.til/d.tumor
    d['file_MB']=[x['file_size']/1e6 for x in rows]
    d['site']=d.index.str[5:7]
    paired=pd.read_csv(B/'paired/cache/manual_paired.csv').set_index('patient_id',verify_integrity=True)
    clinical=pd.read_excel(B/'prognosis/cache/cdr.xlsx')
    raw=pd.read_excel(B/'prognosis/cache/til.xlsx')
    a=raw[raw.Study=='COAD'].set_index('ParticipantBarcode',verify_integrity=True)[['til_percentage']]
    c=a.join(clinical[clinical.type=='COAD'].set_index('bcr_patient_barcode',verify_integrity=True),how='inner')
    c['known_stage']=c.ajcc_pathologic_tumor_stage.str.fullmatch(r'Stage (I{1,3}|IV)[ABC]?',na=False).astype(int)
    assert len(c)==414 and len(c.index.intersection(paired.index))==len(paired)==392
    t=c.loc[paired.index];u=c.drop(paired.index)
    assert t.known_stage.sum()==381
    out=[]
    for name,v,w,metrics in [('scan',d.iloc[:20],d.iloc[20:],['file_MB','tumour_positive_pct','sTIL']),('grade',t,u,['age_at_initial_pathologic_diagnosis','til_percentage'])]:
        for metric in metrics:
            x,y=[s[metric].dropna().to_numpy(float) for s in (v,w)]
            p=(rankdata(np.r_[x,y])[:len(x)].sum()/len(x)-(len(x)+1)/2)/len(y)
            assert abs(p-np.mean((x[:,None]>y)+.5*(x[:,None]==y)))<1e-12
            for group,z,l in [('included',x,len(v)),('remainder',y,len(w))]:
                out.append([name,metric,group,l,len(z),*np.quantile(z,[.25,.50,.75]),p])
    def sites(z):
        f=z.site.value_counts();return dict(n=len(z),sites=len(f),largest=int(f.max()))
    tab=pd.DataFrame(out,columns='selection variable group eligible observed q1 median q3 p_greater_with_half_ties'.split())
    info=dict(pilot=sites(d.iloc[:20]),remainder=sites(d.iloc[20:]),known_stage_graded=int(t.known_stage.sum()),known_stage_omitted=int(u.known_stage.sum()))
    filename=P/'results/selection.csv';j=P/'results/selection_counts.json'
    if '--write' in sys.argv:
        tab.to_csv(filename,index=False)
        j.write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    pd.testing.assert_frame_equal(tab,pd.read_csv(filename),rtol=1e-12,atol=1e-12)
    assert info==json.loads(j.read_bytes())
    print(tab.round(4).to_string(index=False),info)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    main()

