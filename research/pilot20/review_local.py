"""Local inspection only. Generates separate raw-field and prediction pages and a blank reader sheet."""
from pathlib import Path
from PIL import Image
import numpy as np
import csv,sys
b=Path(__file__).resolve().parent
o=b/'cache/review';o.mkdir(parents=True,exist_ok=True)
try_n=4 if '--preview' in sys.argv else 20
files=[b/f'cache/view{i:02}.npz' for i in range(1,try_n+1)]
for f in files:assert f.exists(),f.name
rng=np.random.default_rng(26122604)
entries=[(f,i) for f in files for i in range(4)]
rng.shuffle(entries)
names=[]
header="""<!doctype html><html lang="en"><meta charset="utf-8"><title>Local field review</title>
<style>body{font:17px/1.4 system-ui,sans-serif;max-width:1080px;margin:32px auto;color:#163047}h1{font-size:29px}
main{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:14px}figure{margin:0;border-bottom:1px solid #ccc;padding:5px 0;break-inside:avoid}
img{display:block;width:100%}figcaption{font-weight:600;padding:6px 0}.core{border:1px solid #ffdc00;position:absolute;inset:25%;pointer-events:none}
div{position:relative}p{max-width:820px}.tag{color:#006766;font-weight:bold;font-size:.88em}</style>
<body><p class="tag">LOCAL INSPECTION ONLY &nbsp; / &nbsp; H&amp;E IMAGE FIELDS</p>"""
raw=[header,'<h1>Review before viewing predictions</h1><p>Each image covers roughly 64 µm. The yellow outline marks the central 32 µm counting square. Count only cells whose nuclear centres lie inside it. Use the blank reader sheet. Flag uncertain, damaged or unclassifiable fields. These images alone may lack the broader context needed to designate tumour or stroma.</p><main>']
overlay=[header,'<h1>Model overlays for technical review</h1><p>Yellow outlines mark counting windows. Cyan circles mark HoVer-Net inflammatory predictions. Dark circles mark other model detections. Predictions cannot establish individual cell identity. Keep these overlays separate from independent readings.</p><main>']
for j,(path,i) in enumerate(entries,1):
    iid=f'F{j:03d}'
    with np.load(path,allow_pickle=False) as n:pair=n['vis'][i]
    assert pair.shape==(256,512,3)
    names.append((iid,path.stem[4:],i+1))
    Image.fromarray(pair[:,:256]).save(o/(iid+'.png'))
    Image.fromarray(pair[:,256:]).save(o/(iid+'_overlay.png'))
    raw.append(f'<figure><div><img alt="Raw field {iid}" src="{iid}.png"><span class="core"></span></div><figcaption>{iid}</figcaption></figure>')
    overlay.append(f'<figure><img alt="Overlay {iid}" src="{iid}_overlay.png"><figcaption>{iid}</figcaption></figure>')
for stem,html in [('01_Review',raw),('02_Predictions',overlay)]:
    (o/(stem+'.html')).write_text(''.join(html)+'</main></body></html>',encoding='utf8')
with (o/'Reader_sheet.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['field','reader_code','round','evaluable','tumour_or_stroma_or_uncertain','definite_lymphocytes','other_inflammatory','uncertain_cells','artefact_or_reason','comments'])
    for item,_,_ in names:w.writerow([item]+['']*9)
with (o/'Local_key_do_not_share.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['field','slide_rank','field_index']);w.writerows(names)
print('Prepared',len(entries),'local fields. No human results are recorded.')

