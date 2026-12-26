"""Offline checks for the reviewed edition. No input files modified. Python 3.10 and PyMuPDF."""
from pathlib import Path
import csv,json,hashlib,sys,math,re,unicodedata,tempfile,subprocess,collections,shutil
import fitz
R=Path(__file__).resolve().parent;A=R/'audit';Z=R/'research';D=R/'revision';M=R/'manuscript'
def rows(f):return list(csv.DictReader(f.open(encoding='utf-8-sig')))
def js(f):return json.loads(f.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def digest(x):return hashlib.sha256(x.encode('utf8')).hexdigest()
def insist(ok,note):
    if not ok:raise ValueError(note)
def good(note):print('PASS',note)
ledger=rows(R/'results_ledger.csv');ids={r['result_id'] for r in ledger}
insist(len(ids)==len(ledger),'duplicate IDs')
context=rows(A/'context.csv')
def lines(root,only=None):
    miss=[];cache={}
    for row in context:
        k,i=row['location'].split(':')
        if only and k!=only:continue
        if k not in cache:cache[k]=(root/k).read_text('utf8').splitlines()
        if int(i)>len(cache[k]) or digest(cache[k][int(i)-1])!=row['line_sha256']:miss.append(row['location'])
        if row['ids']:insist(set(row['ids'].split('|'))<=ids,'unresolved ID')
    return miss
bad=lines(M)
insist(not bad,'line mismatches '+repr(bad))
good(f"{len(ids)} ledger rows, {len(context)} locked source contexts, {sum(bool(i['ids']) for i in context)} with result or figure IDs")
with tempfile.TemporaryDirectory() as td:
    f='results.tex';text=(M/f).read_text('utf8')
    for name,start,end in [('sign','$-0.111$','$0.111$'),('denominator','same 324 patients','same 325 patients')]:
        insist(start in text,start)
        (Path(td)/f).write_text(text.replace(start,end,1),'utf8')
        hits=lines(Path(td),f)
        insist(hits==['results.tex:20'],name+' missed')
        good(name+' mutation caught at '+str(hits))
checks=js(A/'verified_inputs.json')
for f,h in checks.items():insist(sha(R/f)==h,f)
good(str(len(checks))+' exact input fingerprints')
# Replay the archived field selectors and original-plan assertions and compare full precision to ledger.
sys.path.insert(0,str(Z/'upgrade'));import audit
audit.paper=None
old=audit.check
def hook(dest,key,source,values,n=3):
    old(dest,key,source,values,n);row=ledger[len(audit.res)-1]
    insist(row['estimand']==key and row['display']==audit.res[-1][3],key)
    a=json.loads(row['full_precision'])
    insist(len(a)==len(values) and all(math.isclose(float(x),float(y),abs_tol=1e-12) for x,y in zip(a,values)),key)
audit.check=hook;audit.test()
good(str(len(audit.res))+' archived result groups and '+str(sum(len(x[3].split())for x in audit.res))+' source values including superseded entries')
# New analyses and repeated displays.
c={(v['series'],v['metric']):v for v in rows(D/'components.csv')}
def point(k,m):return float(c[k,m]['value'])
for k in ['Primary','Saltz','Zhang whole','Zhang tumour','Zhang density']:
    insist(abs(point(k,'rhoS')-point(k,'rhoE')-point(k,'gap'))<1e-12,k)
    if k.startswith('Zhang'):
        for t,u in [('rhoS','dS'),('rhoE','dE'),('gap','dGap')]:insist(abs(point(k,t)-point('Saltz',t)-point(k,u))<1e-12,k+u)
def num(x):return ('%.3f'%float(x))
pr=c['Primary','gap'];macro=(M/'primary-values.tex').read_text()
insist([num(pr[u]) for u in ['value','lo','hi']]==re.findall(r'0\.\d+',macro),'primary interval')
for f,keys,sets,values in [('component-values.tex',['rhoS','rhoE','gap','dS','dE','dGap'],['Saltz','Zhang whole','Zhang tumour','Zhang density'],c),('map-values.tex',['tissueDice','posDice','nativeChange','step3'],['all','exact','resized','within2'],{(r['subset'],r['measure']):r for r in rows(D/'raster.csv')})]:
    lines0=(M/f).read_text().splitlines();insist(len(lines0)==len(keys),f)
    for k,q in zip(keys,lines0):
        expect=[num(values[i,k][v]) for i in sets if (i,k) in values for v in ['value','lo','hi']]
        insist(expect==re.findall(r'-?\d+\.\d+',q),k)
good('matched components and all matched/overlap table estimates and limits')
for endpoint,summary in js(D/'eligibility.json').items():
    insist(sum(summary[k] for k in ('missing','day0','missing_stage','complete'))==summary['n']==392,endpoint)
    insist(json.loads(next(x['full_precision'] for x in ledger if x['result_id']=='N'+endpoint))==summary,endpoint)
    if endpoint=='OS':
        insist([summary[k] for k in ['missing','day0','day0_events','missing_stage','complete','events']]==[1,14,4,11,366,79],'Table I note')
    else:
        z=rows(Z/'extension/clinical/pfi_flow.csv')[0]
        insist([summary[k] for k in ['missing','day0','missing_stage','complete','events']]==[int(z[k]) for k in ['missing_endpoint','nonpositive','incomplete_covariates','n','events']],'S6 PFI')
slides=js(Z/'extension/slides/results/single_flow.json');masks=js(Z/'extension/slides/results/mask_check.json')
insist(slides['paired_dx_biospecimen_counts']==slides['paired_dx_file_counts']=={'1':389,'2':3} and slides['paired_discrepant_slide_sets']==0,'slide multiplicity')
insist(392==masks['matching_positive_count']==masks['matching_pct_within_1e_8']==masks['paired_exact_id'],'Saltz maps')
im=Z/'upgrade/imaging/results'
for a in rows(im/'patch_performance.csv'):
    t={row['']:row for row in rows(im/(a['model']+'_'+a['method']+'.csv'))}
    total=lambda k:sum(int(t[k][h]) for h in t)
    insist(sum(total(k) for k in t)==int(a['patches'])==7180 and total('BACK')==847 and total('MUS')==592,'S4 denominators')
    insist(a['muscle_to_stroma']==t['MUS']['STR'] and a['bg_correct']==t['BACK']['BACK'],'S4 cells')
    insist(int(a['fallback'])==dict(Raw=0,Reinhard=1,Macenko=16)[a['method']],'stain fallback')
    insist(abs(float(a['precision'])-int(t['STR']['STR'])/sum(int(t[k]['STR']) for k in t))<1e-12 and abs(float(a['recall'])-int(t['STR']['STR'])/total('STR'))<1e-12,'stroma metrics')
for a in rows(im/'external.csv'):insist(int(a['n'])==2770 and int(a['overlap_864'])==0,'Finnish transfer')
for a in ['positive_n','negative_n']:
    t=rows(Z/'extension/vision/results/tissue_counts.csv')
    insist(sum(int(v[a]) for v in t)==144 and next(int(v[a]) for v in t if v['label']=='STR')==19,'pilot tissue counts')
good('OS and PFI eligibility, S4 confusion matrices and denominators, 392 Saltz maps, pilot arm counts')
def holm(seq,m):
    idx=sorted(range(len(seq)),key=seq.__getitem__);out=[0]*len(idx);mx=0.
    for i,j in enumerate(idx):
        mx=max(mx,seq[j]*(m-i));out[j]=min(1,mx)
    return out
for name,m in [('alternate_gap',4),('rna_gap',5),('phenotype_pairs',5),('tsr',4)]:
    vals=[x for x in rows(Z/'upgrade/results'/(name+'.csv')) if x['p']]
    for col,adj in [('p','holm')]+([('equiv_p','equiv_holm')] if name=='alternate_gap' else []):
        a=holm([float(x[col]) for x in vals],m)
        insist(all(abs(t-float(x[adj]))<1e-11 for x,t in zip(vals,a)),name)
for a in rows(Z/'upgrade/results/alternate_gap.csv'):
    insist(max(float(a[u]) for u in ['lower_test','upper_test'])==float(a['equiv_p']),'equivalence')
ms=js(Z/'upgrade/structure/results/interaction.json')
insist((1+ms['extreme'])/(1+ms['permutations_valid'])==ms['p_two_sided'],'permutation')
h=rows(Z/'upgrade/survival/results/time_tests.csv')
insist(all(abs(float(x['p_Holm'])-y)<1e-10 for x,y in zip(h,holm([float(x['p']) for x in h],2))),'time')
good('Holm families, reserved slots, two one-sided maximum and studentised permutation tail')
insist(sha(D/'PLAN.md')==(D/'PLAN.time').read_text().split()[1].lower(),'plan drift')
g=rows(D/'grades.csv')
G=[[int(v[str(j)]) for j in range(4)]for v in g]
insist(G==[[46,190,17,0],[2,38,57,2],[0,3,28,2],[0,0,4,3]],'Fig 3 matrix')
for k,tab in [('TIL_grade',G),('stromal_grade',zip(*G))]:
    n=sum(math.comb(sum(x),2)for x in tab)
    insist(abs(n/math.comb(392,2)-point('Ties',k))<1e-12,k)
q=rows(Z/'extension/stats/results/simulations.csv')[0]
insist([int(q[a])for a in ['replicates','directional_count','absolute_count']]==[200000,186,187],'conditional tails')
reg=[x for x in rows(Z/'pathology/results/regions.csv') if x['radius']=='6']
summ=lambda k:sum(int(a[k])for a in reg)
insist(len(reg)==69 and [summ(k)for k in ['windows','cores','inflammatory','lymph','immune','tp','plasma','gran','connective','epithelial','no_pair']]==[1175,1035,1147,2413,3164,761,231,24,48,5,78],'DigestPath totals')
cell={v['metric']:float(v['estimate'])for v in rows(Z/'pathology/results/cell_metrics.csv')if v['radius']=='6'}
for metric,x in [('lymph_precision',761/1147),('lymph_recall',761/2413),('immune_precision',1016/1147),('immune_recall',1016/3164),('pixel_precision',summ('overlap')/summ('up')),('pixel_recall',summ('overlap')/summ('ut'))]:
    insist(abs(cell[metric]-x)<1e-10,metric)
insist(num(2*summ('overlap')/(summ('up')+summ('ut')))=='0.625','pixel Dice')
for a in rows(Z/'upgrade/imaging/results/external.csv'):
    v=rows(Z/'upgrade/imaging/results'/(a['model']+'_Finland.csv'))
    n=int(v[0]['Stroma'])
    insist(abs(n/sum(int(y['Stroma']) for y in v)-float(a['precision']))<1e-10,'Finland precision')
    insist(abs(n/sum(int(v[0][j])for j in ['Stroma','Tumor','Other'])-float(a['recall']))<1e-10,'Finland recall')
curves=[x for x in rows(Z/'prediction/results/decisions.csv') if x['model']=='both minus epithelial']
insist(len(curves)==52 and all(float(x['lo'])<0<float(x['hi'])for x in curves),'decision bands')
insist(all(float(x['at_risk'])<=float(x['n']) and float(x['lo'])<=float(x['hi']) for x in rows(Z/'upgrade/survival/results/bands.csv')),'risk sets / band order')
for a in rows(D/'threshold.csv'):
    insist(a['admissible']=='False' and float(a['basis_min'])>0 and (float(a['gene'])<0 if not a['ratio'] else float(a['minimum_eigenvalue'])<0),'inadmissible threshold')
insist(js(D/'intersections.json')['Wu and Zhang and RNA']==156,'shared complete cases')
good('plan fingerprint, grade counts and ties, simulation tails, immune matching, pixel ratios, Finnish matrices, time curves, net benefit and reliability constraints')
art=(M/'article.tex').read_text('utf8')
abstract=art.split(r'\begin{abstract}')[1].split(r'\end{abstract}')[0]
abstract=re.sub(r'\\primary\w+\{\}','0.000',abstract)
wc=len(abstract.split())
insist(190<=wc<=230 and '\n\n' not in abstract,'abstract')
good(str(wc)+' whitespace tokens in one abstract paragraph, replacing each numeric macro by one token')
subprocess.run([sys.executable,'-B',str(D/'metrics.py'),'--check'],check=True)
for j,v in enumerate((r for r in ledger if r['result_id'].startswith('S7CI')),1):
    cited=json.loads(v['full_precision'])
    insist(len(cited)==4 and all(z in rows(Z/'prediction/results/performance.csv')for z in cited),'S7 precision')
    insist(v['display']==(M/'time-effects.tex').read_text('utf8').splitlines()[30+j],'S7 context')
insist(j==4,'S7 series')
order=(A/'citation_order.txt').read_text().splitlines()
bbl=(A/'Main.bbl.txt').read_text('utf8')
insist(order==re.findall(r'\\bibitem\{(.*?)\}',bbl),'reference order')
tex='\n'.join((M/f).read_text('utf8') for f in ['article.tex','results.tex','discussion.tex'])
insist(order==list(dict.fromkeys(n for row in re.findall(r'\\cite\{([^}]+)\}',tex)for n in row.split(','))),'first appearance')
insist(set(order)==set(re.findall(r'@\w+\{([a-z][^,]+),',(M/'references.bib').read_text('utf8'))),'unused or missing reference')
labs=re.findall(r'\\label\{([^}]+)\}',tex+'\n'+(M/'table1.tex').read_text()+(M/'table2.tex').read_text())
ref=list(dict.fromkeys(re.findall(r'\\ref\{([^}]+)\}',tex)))
insist(len(set(labs))==len(labs) and set(ref)<=set(labs),'references')
for prefix in ['fig:','tab:']:insist([x for x in ref if x.startswith(prefix)]==[x for x in labs if x.startswith(prefix)] if prefix=='fig:' else [x for x in ref if x.startswith(prefix)]==['tab:1','tab:2','tab:synthesis','tab:checks'],prefix)
for p in M.glob('*.tex'):
    raw=p.read_text('utf8')
    prose='\n'.join(re.split(r'(?<!\\)%',line)[0] for line in raw.splitlines())
    for l,r in [('{','}'),('[',']'),('(',')')]:
        clean=re.sub(r'\\[{}]','',prose);insist(clean.count(l)==clean.count(r),p.name+' '+l)
    insist(prose.count('$')%2==0,p.name+' maths')
    insist(not re.search(r'\b(?:cology|til_v2|MultiModal_Audit)\b|turn\d+search||\.svs|\.npz|\.pth|\b([A-Za-z]{3,})\s+\1\b',prose,re.I),p.name+' debris')
good(f'{len(order)} references in first-use order, labels, delimiters and prose scans')
for q in rows(A/'figure_map.csv'):
    insist(sha(R/q['asset'])==q['sha256'],q['asset'])
    for h in q['inputs'].split('|'):
        if h:insist((R/h).is_file(),h)
snap=js(A/'pages.json');pages={};urls=set()
for name,expected in [('Main',8),('Supplement',13)]:
    doc=fitz.open(R/'reports'/('Colon_Cancer_Lymphocyte_Assessment.pdf' if name=='Main' else 'Measurement_Validity_and_Prognostic_Analyses.pdf'));insist(len(doc)==expected,name)
    for p in doc:
        code=name[0]+str(p.number+1)
        t=' '.join(unicodedata.normalize('NFKC',p.get_text()).split());pages[code]=t
        insist(len(t)>300 and not re.search(r'\?\?|\ufffd|\$|\b[cC]ology\b|',t),code+' rendering')
        insist(snap[code]['numeric']==re.findall(r'[−+-]?\d+(?:[.,]\d+)*%?',t),code+' signed numeric sequence')
        insist(snap[code]['sha256']==digest(t),code+' context')
        urls.update(k['uri']for k in p.get_links()if 'uri'in k)
    log=(A/(name+'.log.txt')).read_text('utf8')
    insist(not re.search('undefined|multiply defined|Missing character|^!',log,re.I|re.M),name+' log')
    over=re.findall(r'Overfull .*?\(([\d.]+)pt',log)
    insist(all(float(t)<=3 for t in over),name+' overfull')
    good(f'{name} {len(doc)} pages, {len(over)} overfull, {log.count("Underfull")} underfull')
for key,segment in {'M1':['0.146','0.072','0.219','392','324'],'M4':['−0.111','−0.187','−0.038','0.0168','−0.298','−0.495','−0.100'],'M5':['−0.129','0.347'],'M7':['−0.298','−0.495','−0.100'],'S4':['−1.386','−1.328'],'S5':['69.2 (66.2–72.0)'],'S9':['−0.072','−0.153'],'S10':['−0.471','−0.828','−0.152'],'S11':['0.316','−0.012','−0.011'],'S12':['TRIPOD+AI','18a','Missing'],'S13':['REMARK','20 Clinical value']}.items():
    for w in segment:insist(w in pages[key],key+' '+w)
for code,j in [('M',[1,2,4,5,5,6]),('S',[1,4,5,6,6,7,8,9,10,11,11])]:
    for i,p in enumerate(j,1):insist('Fig. '+('S' if code=='S' else '')+str(i)+'.' in pages[code+str(p)],str(i))
for j,i in enumerate([1,2,3,5,7,9,10,11],1):insist('TABLE S'+str(j) in pages['S'+str(i)],'Table '+str(j))
for i,n in enumerate([3,4,7,7],1):insist('TABLE '+'I'*i in pages['M'+str(n)] if i<4 else 'TABLE IV' in pages['M7'],'table main')
insist(pages['S12'].index('TRIPOD+AI')<pages['S12'].index('18a'),'checklist heading')
insist(all(k['exit_code']==0 for k in js(A/'build.json')),'build exits')
good(str(len(snap))+' full rendered text contexts, '+str(sum(len(p['numeric'])for p in snap.values()))+' signed numeric tokens including labels and citations')
good('17 figure assets, caption order and table/checklist pages. '+str(len(urls))+' unique external PDF links')
print('BLOCKED independent confirmation for every underlying image, every DOI landing page and author-only declarations. See QA_AUDIT_REPORT.md for coverage boundaries.')

registry=rows(A/'registry_checks.csv')
insist(order==[x['key'] for x in registry] and len(order)==39,'citation list and source order')
insist(sum(x['verified_doi']=='True' for x in registry)==38,'DOI registry records')
with fitz.open(R/'reports/Colon_Cancer_Lymphocyte_Assessment.pdf')as d:
    mainlinks={x['uri'] for p in d for x in p.get_links() if 'uri' in x}
    for record in registry:
        insist(record['url'] in mainlinks,'unlinked citation '+record['key'])
    for k in ['References','Conclusion','Data and declarations']:insist(k in [x[1] for x in d.get_toc()],k)
with fitz.open(R/'reports/Measurement_Validity_and_Prognostic_Analyses.pdf')as d:
    nav=[n[2] for n in d.get_toc()if re.match(r'^S[1-8]\.',n[1])]
    insist(nav==[1,2,4,5,6,10,12,13],'supplement bookmarks')
for row in ledger:
    if row['result_id'].startswith('S7CI'):
        exact=row['display'].replace('&',' ').replace(chr(92),'')
        insist(' '.join(exact.split()) in pages['S10'],'S7 rendered '+row['result_id'])
for name in ['S7','S8']:
    insist(name in pages['S12' if name=='S7'else'S13'],'checklist')
insist('0.083' in pages['M4'] and '−0.161' in pages['M4'] and '−0.011' in pages['M4'],'restricted map results')
good('all 39 references carry their recorded links, S1 to S8 bookmarks and per-model bootstrap intervals')
