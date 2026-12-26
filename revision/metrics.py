"""Generate the four S7 rows from the validated prediction table. Use --check to compare."""
import csv,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def get():
    with (root/'research/prediction/results/performance.csv').open(encoding='utf8') as inp:
        data={(r['cohort'],r['model'],r['metric']):r for r in csv.DictReader(inp)}
    for c,cn in [('core','Core'),('extended','Extended')]:
        for m,mn in [('epithelial',''),('both',' + AI')]:
            values=[];source=[]
            for key,scale,places in [('predicted',100,2),('AUC',1,3),('Brier',1,4),('slope',1,3)]:
                r=data[c,m,key];source.append(r)
                v,lo,hi=[f'{float(r[k])*scale:.{places}f}' for k in ['value','lo','hi']]
                values.append(f'{v} ({lo}, {hi})')
            yield c,m,cn+mn+' & '+' & '.join(values)+r'\\',source
if __name__=='__main__':
    f=root/'manuscript/time-effects.tex';lines=f.read_text('utf8').splitlines()
    rendered=[x[2] for x in get()]
    if '--check' in sys.argv:
        if lines[31:35]!=rendered:raise ValueError('Table S7 estimates or intervals changed')
        print('PASS S7 four models, 16 estimates and 32 paired-bootstrap endpoints')
    elif '--write' in sys.argv:
        lines[31:35]=rendered
        f.write_text('\n'.join(lines)+'\n',encoding='utf8',newline='\n')
    else:raise SystemExit('use --check or --write')

