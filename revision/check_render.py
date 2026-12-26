"""Compare rendered page samples with the reviewed local edition, independent of PDF timestamps."""
from pathlib import Path
import fitz,hashlib,json
R=Path(__file__).resolve().parents[1]
record=json.loads((R/'audit/render_sha256.json').read_bytes())
seen=set()
for item in ('Main','Supplement'):
    with fitz.open(R/'reports'/('Colon_Cancer_Lymphocyte_Assessment.pdf' if item=='Main' else 'Measurement_Validity_and_Prognostic_Analyses.pdf')) as doc:
        for p in doc:
            key=item+str(p.number+1)
            seen.add(key)
            image=p.get_pixmap(dpi=200,colorspace=fitz.csRGB,alpha=False)
            value=[image.width,image.height,hashlib.sha256(image.samples_mv).hexdigest()]
            if record.get(key)!=value:raise RuntimeError('Inspect changed rendering for '+key)
        print('PASS',item,len(doc),'pages at 200 dpi')
if seen!=set(record):raise RuntimeError('page set changed')

