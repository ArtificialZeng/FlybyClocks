"""From pdftotext -layout extractions of the two published PDFs, write SR04.txt."""
from pathlib import Path
import re
s=Path('cai.txt').read_text()
rows=['id lab total_ng blank_pct d84 d84err d88 d88err mu84 mu84err R87 R87err R87err_ppm cycles Rb_ppm Sr_ppm r87Rb_86Sr err']
for line in s.splitlines():
 a=line.strip().split()
 if not a or not re.fullmatch('L[1-5]_[A-Za-z]+6?',a[0]):continue
 if a==['L5_Logan','e.c.']:continue
 assert a[1] in ['VUW','Bremen']
 vals=a[-16:]
 assert len(list(map(float,vals)))==16
 rows.append(' '.join(a[:2]+vals))
assert len(rows)==47
p=Path('sr.txt').read_text()
elements=re.findall(r'(?m)^\s*Element\s+(IS17M-15)\s+(S10)\s*$',p)
concs=re.findall(r'(?m)^\s*Sr\s+(\d+)\s+(\d+)\s*$',p)
assert len(elements)==len(concs)==1
ppm=dict(zip(elements[0],concs[0]))
headers=['id Sr_ppm mu84 mu84err R87 R87err']
for name,prefix in [('S10','Average'),('IS17M-15',r'Session\s+1\s+1')]:
    hits=re.findall(name+r'\s+'+prefix+r'\s+0\.\d+\s+0\.\d+\s+(\d+)\s+(\d+)\s+(0\.\d+)\s+(0\.\d+)',p)
    assert len(hits)==1
    headers.append(' '.join([name,ppm[name],*hits[0]]))
Path('SR04.txt').write_bytes(('\n'.join(headers+rows)+'\n').encode('ascii'))
