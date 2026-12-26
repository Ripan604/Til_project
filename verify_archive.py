from pathlib import Path
import hashlib
base=Path(__file__).resolve().parent
records=(base/'SHA256SUMS.txt').read_text('utf8').splitlines()
for row in records:
    h,name=row.split('  ',1)
    if hashlib.sha256((base/name).read_bytes()).hexdigest()!=h:raise ValueError(name)
print('Checked',len(records),'files against the integrity manifest.')
