"""Build the two IEEE projects, logging diagnostics in the build directory."""
from pathlib import Path
import subprocess as sp,sys,re
p=Path(__file__).resolve().parent/'paper'
def run(args):
    z=sp.run(args,cwd=p,capture_output=True)
    if z.returncode:
        print(z.stdout.decode('utf8',errors='replace')[-2000:])
        raise RuntimeError(args)
for s in sys.argv[1:] or ['main','supplement']:
    pdf=['pdflatex','-interaction=nonstopmode','-halt-on-error','-file-line-error',s+'.tex']
    run(pdf)
    if s=='main':run(['bibtex',s])
    for _ in range(2):run(pdf)
    data=(p/(s+'.log')).read_text('utf8',errors='replace')
    print(*[x for x in data.splitlines() if re.search('Warning|Overfull|Output written',x)],sep='\n')
    assert not re.search('undefined|multiply defined',data,re.I)
    assert not any(float(i)>5 for i in re.findall(r'Overfull \\[hv]box \(([\d.]+)pt',data))
