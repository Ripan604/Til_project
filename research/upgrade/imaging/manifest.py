"""Record byte fingerprints of read-only inputs. Run from project root."""
import hashlib,json,pathlib,sys,importlib.metadata as meta
base=pathlib.Path(__file__).resolve().parent
root=base.parents[1]
sys.path.insert(0,str(root/'extension/vision/cache/packages'))
def digest(f):
    with f.open('rb') as h:
        q=hashlib.sha256()
        for b in iter(lambda:h.read(1<<20),b''):q.update(b)
        return q.hexdigest()
files=['phase0/ANALYSIS_PLAN.md','paired/cache/manual_paired.csv','prognosis/cache/til.xlsx','extension/slides/cache/files.json','extension/slides/cache/mask_check.csv','extension/vision/colour.py','extension/vision/models.py','extension/vision/probes.py','extension/vision/results/validation_confusion.csv','extension/vision/results/DenseNet-121_test.csv']
files += ['extension/vision/cache/'+s for s in ['hub/checkpoints/densenet121-a639ec97.pth','DenseNet-121-features.npy','probes.npz','CRC-VAL-HE-7K.zip','resnet18-kather100k.pth']]
if __name__=='__main__':
    m=dict(inputs={f:{'sha256':digest(root/f),'bytes':(root/f).stat().st_size} for f in files},python=sys.version,packages={k:meta.version(k) for k in ['numpy','scipy','scikit-learn','torch','torchvision','opencv-python-headless','Pillow','pandas','openpyxl','threadpoolctl']})
    p=base/'LOCK.json'
    if p.exists():
        assert m==json.loads(p.read_bytes())
    else:p.write_text(json.dumps(m,indent=2),encoding='utf8')
    s=''.join(digest(base/k)+'  '+k+'\n' for k in ['ADDENDUM.md','LOCK.json','manifest.py'])
    dest=base/'LOCK.sha256'
    if dest.exists():assert dest.read_text()==s
    else:dest.write_text(s)
    print(s)
