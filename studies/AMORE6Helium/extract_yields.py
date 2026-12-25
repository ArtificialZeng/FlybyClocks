"""Pack numerical yield columns from Heger & Woosley (arXiv 0803.3161v1) Tables 7–14.
Run pdftotext -layout yields.pdf yields.txt first. No modelling or optimization.
"""
from pathlib import Path
from decimal import Decimal as D, getcontext
import re,hashlib
getcontext().prec=60
src=Path('yields.txt').read_text()
grid={}
rx=re.compile(r'^\s*(\d{1,2})\s*([A-Z][a-z]?)\s+([0-9].*)$')
for t in range(7,15):
    section=src.split(f'TABLE {t}\n',1)[1].split(f'TABLE {t+1}\n',1)[0]
    group={}
    for line in section.splitlines():
        if line.startswith('isotope'):
            masses=list(map(int,re.findall(r'(\d+) M⊙',line.split('isotope')[1])))
            assert len(masses)==(4 if t in (10,11) else 9)
        m=rx.match(line)
        if not m:continue
        row=line.replace('−','-')
        for s in re.split(r'(?<=\d)\s+(?=\d+\s*[A-Z][a-z]?\s+\d)',row):
            match=rx.match(s)
            if not match: raise ValueError((t,s))
            a,z,x=match.groups()
            x=re.sub(r'×10\s*([+-]?\d+)',r'e\1',x)
            val=x.split()
            assert len(val)==len(masses),(t,a,z,val)
            assert a+z not in group,(t,a,z)
            group[a+z]=list(map(D,val))
    if t==7: reference=set(group)
    assert set(group)==reference,(t,reference-set(group),set(group)-reference)
    print(t,len(group),len(masses))
    for j,m in enumerate(masses):grid[t,m]={k:row[j]for k,row in group.items()}
fields='1H 2H 3He 4He 12C 13C 14N 15N 16O 17O 18O'.split()
out=['table mass '+' '.join(fields)+' sum']
for (t,m),g in grid.items():
    assert 0<sum(g.values())<m and min(g.values())>=0
    out.append(' '.join([str(t),str(m)]+[str(g[k].normalize())for k in fields]+[str(sum(g.values()))]))
data=('\n'.join(out)+'\n').encode('ascii')
Path('yields.dat').write_bytes(data)
print(len(out)-1,len(data),hashlib.sha256(data).hexdigest())
