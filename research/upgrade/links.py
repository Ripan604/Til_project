"""Compare every PDF citation URL with independent registry or article metadata and probe redirects."""
import csv,re,json,fitz,requests,concurrent.futures,html
from pathlib import Path
u=Path(__file__).resolve().parent
base=u/'literature'
if not base.exists():base=u.parent/'phase0/evidence'
b={q['key']:q for q in json.loads((base/'bibliography.json').read_bytes())}
for q in json.loads((u/'results/sources.json').read_bytes()):
    b[q['key']]=dict(work=q['title'],url='https://doi.org/'+q['doi'],alternate=[('Full text','https://pmc.ncbi.nlm.nih.gov/articles/'+q['pmc']+'/')],registry='Journal XML')
b['fin']=dict(work='Histopathological image patches from colorectal cancer with three classes: tumor, stroma and other',url='https://doi.org/10.17632/37t2d6xmy2.1',alternate=[('Data','https://data.mendeley.com/datasets/37t2d6xmy2/1')],registry='Mendeley Data')
with (u/'results/source_access.csv').open(encoding='utf8') as log:
    for z in csv.DictReader(log):
        if z['key'] in ('unet','lizard'):
            b[z['key']]=dict(work=z['title'],url=z['embedded_url'],registry='Crossref',alternate=[('Author preprint',z['access_route']),('Crossref',z['metadata_url'])])
def ledger(n):
    with (base/n).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
checks={x['doi'].lower():x['pmc'] for x in ledger('article_checks.csv')}
backups={x['pmc']:x['url'] for x in ledger('article_pdfs.csv') if x['signature']=='PDF' and x['status']=='200'}
for row in b.values():
    key=checks.get(row['url'].split('doi.org/')[-1].lower())
    if key in backups:row['alternate'].insert(0,['Article PDF',backups[key]])
doc=fitz.open(u/'paper/main.pdf')
urls={l['uri'] for p in doc for l in p.get_links() if l.get('uri')}
order=re.findall(r'\\bibitem\{([^}]+)\}',(u/'paper/main.bbl').read_text('utf8'))
assert len(order)==36
expect={b[key]['url'] for key in order}
print(len(urls),len(order),urls-expect,expect-urls)
assert expect==urls
def inspect(key):
    q=b[key];s=q['url']
    try:
        with requests.get(s,timeout=(6,12),stream=True,headers={'User-Agent':'Academic reference link check/1.0'}) as r:
            status=str(r.status_code);url=r.url.split('?')[0]
            if r.ok:
                text=next(r.iter_content(32000),b'').decode('utf8','replace')
                if re.search(r'Just a moment|Client Challenge|Checking your browser|Verify you are human|Attention Required',text,re.I):status+=' challenge'
    except requests.RequestException as e:status=type(e).__name__;url=''
    print(key,status,flush=True)
    return [order.index(key)+1,key,q['work'],s,q.get('registry',''),status,url]
with concurrent.futures.ThreadPoolExecutor(5) as pool:
    rows=list(pool.map(inspect,order))
with (u/'results/reference_check.csv').open('w',encoding='utf8',newline='') as f:
    w=csv.writer(f);w.writerow(['citation','key','title','embedded_url','metadata','http','destination']);w.writerows(rows)
head="""<!doctype html><meta charset=utf-8><title>Sources | Colon cancer lymphocyte assessment</title>
<style>body{font:16px/1.55 system-ui;color:#163647;max-width:1060px;margin:44px auto;padding:0 20px}h1{line-height:1.12}a{color:#00675e}td{padding:10px 6px;vertical-align:top;border-bottom:1px solid #c2d8dd}small{color:#425361}</style>
<h1>References and source links</h1><p>Numbers follow the IEEE paper. The primary title links match the PDF. Alternate routes lead to journal articles, repository copies or bibliographic records. A publisher may require scripts or a subscription. An HTTP response alone cannot certify article identity or access.</p><table>"""
for i,k,t,s,m,status,url in rows:
    alt=' · '.join(f'<a href="{html.escape(y)}">{html.escape(x)}</a>' for x,y in b[k]['alternate'])
    head+=f'<tr><td>{i}</td><td><a href="{s}">{html.escape(t)}</a><br><small>{html.escape(s)}</small></td><td>{alt}</td></tr>'
(u/'Reference_Index.html').write_text(head+'</table>',encoding='utf8')
