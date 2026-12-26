"""Run audit.py first. Supply the same optional extracted LaTeX directory.
Inventory printed numerical candidates separately from the inferential audit.
"""
import csv, re, sys
from collections import Counter, defaultdict
from pathlib import Path
from audit import textnums
u=Path(__file__).resolve().parent
p=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else u/'paper'
out=u/'results'
matches=defaultdict(list)
seen=set()
with (out/'metric_ledger.csv').open(encoding='utf8',newline='') as f:
    ledger=list(csv.reader(f))[1:]
for name,label,source,nums,line in ledger:
    assert line.isdigit(),(name,label)
    seq=nums.split()
    matches[name,int(line)].append((seq,label,source))
    seen.update(seq)
counts=Counter()
extra=set()
with (out/'number_inventory.csv').open('w',encoding='utf8',newline='') as f:
    w=csv.writer(f)
    w.writerow(['file','line','position in filtered line','token','classification','metric on this line','source'])
    for path in sorted(p.rglob('*.tex')):
        for line,s in enumerate(path.read_text('utf8').splitlines(),1):
            s=re.split(r'(?<!\\)%',s)[0]
            s=re.sub(r'\\(?:cite|label|ref|eqref|url|includegraphics|texttt|input|bibliography)(?:\[[^\]]*\])?\{[^}]*\}', '', s)
            s=re.sub(r'\\(?:vspace|hspace|fontsize|setlength|renewcommand)\*?\{[^}]*\}(?:\{[^}]*\})?', '',s)
            s=re.sub(r'[-+]?(?:\d*\.)?\d+(?:em|ex|pt|mm|cm|in|\\(?:line|column|text)width)','',s)
            s=re.sub(r'\[\d+(?:[-, ]+\d+)*\]','',s)
            nums=textnums(s)
            hits=defaultdict(list)
            for seq,key,source in matches[path.relative_to(p).with_suffix('').as_posix(),line]:
                for i in range(len(nums)-len(seq)+1):
                    if nums[i:i+len(seq)]==seq:
                        for j in range(i,i+len(seq)):hits[j].append((key,source))
                        break
            for i,token in enumerate(nums):
                if hits[i]:kind='ledger sequence on this line'
                elif token in seen:kind='same value elsewhere, check context'
                else:
                    kind='design, descriptive or other, check manually'
                    if '.' in token:extra.add(token)
                counts[kind]+=1
                w.writerow([path.name,line,i+1,token,kind,' | '.join(t[0] for t in hits[i]),' | '.join(t[1] for t in hits[i])])
report=['Numerical review of the IEEE manuscript and supplement',
        f'{len(ledger)} source comparisons covering {sum(len(r[3].split()) for r in ledger)} rounded entries in metric_ledger.csv.',
        f'{sum(counts.values())} numerical candidates in the LaTeX inventory.']+[f'{v}  {k}' for k,v in counts.items()]
report+=['Additional decimal tokens for review: '+', '.join(sorted(extra)), '',
 'The ledger tests sequences of rounded values against exported results. Different tests can share a token.',
 'The inventory scans all .tex files. It filters markup, citation commands, reference numbers, units of layout,',
 'the standard 95% interval label, and some identifiers. Formula constants and dates can remain.',
 'It does not parse the bibliography, images or numbers written in words. Repeated values need context.',
 'A numerical match alone cannot verify interpretation, authorship or provenance. Review source tables and figures manually.']
(out/'number_review.txt').write_text('\n'.join(report)+'\n',encoding='utf8')
print('\n'.join(report))
