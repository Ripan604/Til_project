"""Optional source-data runs in a separate working tree. No data download by default."""
from pathlib import Path
import shutil,subprocess as sp,sys,os,argparse,hashlib,json
U=Path(__file__).resolve().parent
R=U.parent
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('task',choices=['offline','inputs','human','structure','survival','design','patches','artwork'],default='offline',nargs='?')
    task=a.parse_args().task
    if not __debug__:raise ValueError('Use Python without -O')
    def run(path,*args):
        print('Running',path,flush=True)
        sp.run([sys.executable,'-B',str(R/path),*args],check=True,cwd=R,env={**os.environ,'PYTHONUTF8':'1'})
    def frozen():
        for name,expected in json.loads((U/'inputs.json').read_bytes())['sha256'].items():
            if hashlib.sha256((U/name).read_bytes()).hexdigest()!=expected:raise ValueError('Unexpected input bytes for '+name)
    if task=='offline':run('upgrade/audit.py')
    if task=='inputs':
        run('paired/manual.py','--fetch-only')
        for k in ['prognosis/survival','paired/manual','replication/contrast','extension/rna/molecular','extension/rna/verify']:run(k+'.py')
        frozen()
    if task in ['human','structure','survival']:frozen()
    if task=='human':
        for f in ['sources','paired_tests','review_checks','error_channels','flow']:run('upgrade/'+f+'.py')
    if task=='structure':
        for f in ['inputs','msi','review_extension','sites','latent','validate','plot']:run('upgrade/structure/'+f+'.py')
    if task=='survival':
        if not shutil.which('g++'):raise RuntimeError('g++ with OpenMP required')
        for f in ['fit','verify','plot']:run('upgrade/survival/'+f+'.py')
    if task=='design':
        run('extension/slides/single.py')
        run('upgrade/imaging/design.py')
    if task=='patches':
        if not (U/'imaging/results/design.json').exists():raise RuntimeError('Missing design record')
        (U/'imaging/cache').mkdir(exist_ok=True)
        for f in ['range_download','probe_data','probes','validate']:run('extension/vision/'+f+'.py')
        for f in ['validate','finnish','draw']:run('upgrade/imaging/'+f+'.py')
    if task=='artwork':
        dst=U/'paper/figures';dst.mkdir(exist_ok=True,parents=True)
        for f in ['figures','flow','summary_figure','structure/plot','survival/plot']:run('upgrade/'+f+'.py')
        for f in ['structure/results/site_sensitivity.pdf','survival/results/effects.pdf']:shutil.copy2(U/f,dst)
        if (U/'plot-source/draw.py').is_file():
            run('upgrade/plot-source/draw.py')
            for name in ['assessment','paired-grades','incremental-benefit']:shutil.copy2(U/'figures'/(name+'.pdf'),dst)
if __name__=='__main__':main()
