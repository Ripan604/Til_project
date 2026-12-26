"""python build.py   |   clean IEEEtran build, no patient-level files or network needed."""
from pathlib import Path
import os,re,shutil,subprocess,tempfile,json,time
root=Path(__file__).resolve().parent
source=root/'manuscript'
audit=root/'audit'
env=dict(os.environ, max_print_line='2000')
env['TEXINPUTS']='.'+os.pathsep+(source/'tex-support').as_posix()+os.pathsep+env.get('TEXINPUTS','')
def clean(s):
    s=re.sub(r'C:/Users/[^/\n]+\n?[^/\n]*/AppData/', '<home>/AppData/',s,flags=re.I)
    for x,y in [(str(Path.home()),'<home>'),(str(root),'<root>'),(str(work),'<build>')]:
        for k in [x,x.replace('\\','/')]:s=s.replace(k,y)
    s=s.replace('/'+Path.home().name+'/AppData/', '/<user>/AppData/')
    return re.sub(r'[a-zA-Z]:[\\/][^()\n<>]*[\\/]([^\\/()\n<> ]+\.(?:sty|tex|def|cfg|fd|pfb|pdf|map|enc|ldf|clo|bst))',r'<tex>/\1',s)
rows=[]
with tempfile.TemporaryDirectory(prefix='til-') as td:
    work=Path(td)
    for ext in ['tex','bib','bst','cls']:
        for f in source.glob('*.'+ext):shutil.copy2(f,work/f.name)
    shutil.copytree(source/'figures',work/'figures')
    for kind in ['Main','Supplement']:
        doc=kind.lower()
        latex=['pdflatex','-interaction=nonstopmode','-halt-on-error','-file-line-error','-recorder',doc+'.tex']
        for j,cmd in enumerate([latex]+([['bibtex',doc]] if kind=='Main' else [])+[latex,latex]):
            start=time.monotonic()
            v=subprocess.run(cmd,cwd=work,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            txt=clean(v.stdout.decode('utf8',errors='replace'))
            rows.append(dict(document=kind,pass_number=j+1,command=' '.join(cmd),seconds=round(time.monotonic()-start,3),exit_code=v.returncode))
            (audit/'build.json').write_text(json.dumps(rows,indent=2))
            if v.returncode:print(txt[-1800:]);raise SystemExit(v.returncode)
        for suffix in (['log','blg','bbl'] if kind=='Main' else ['log']):
            txt=clean((work/(doc+'.'+suffix)).read_text('utf8',errors='replace'))
            (audit/(kind+'.'+suffix+'.txt')).write_text(txt,encoding='utf8')
            if suffix=='log':
                for line in txt.splitlines():
                    if any(k in line for k in ['Overfull','Output written','Warning','Missing character']):print(line[:145])
        inputs=sorted(set(Path(k[6:]).name for k in (work/(doc+'.fls')).read_text('utf8',errors='replace').splitlines() if k.startswith('INPUT ')))
        (audit/(kind+'.inputs')).write_text('\n'.join(inputs),encoding='utf8')
        shutil.copyfile(work/(doc+'.pdf'),root/'reports'/('Colon_Cancer_Lymphocyte_Assessment.pdf' if kind=='Main' else 'Measurement_Validity_and_Prognostic_Analyses.pdf'))
print('Clean build complete.')
