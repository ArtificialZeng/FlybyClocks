"""Pack C, O and Si isotope masses from three published pair-instability grids.
Use pdftotext -layout on both arXiv PDFs. Run beside the VizieR TK table.
"""
from pathlib import Path
import re,hashlib
from decimal import Decimal
def read(name):return Path(name).read_text()
fields='12C 13C 16O 17O 18O 28Si 29Si 30Si'.split()
models={}
hw=read('hw.txt').split('Table 3: Yields (in solar masses)')[1].split('Table 3: (continued)')[0]
masses=hw.splitlines()[1].split()[1:]
assert list(map(int,masses))==list(range(65,131,5))
for isotope in fields:
 a,z=re.match(r'(\d+)([A-Za-z]+)',isotope).groups()
 line=re.search(r'\n\s*'+a+r'\s*\n\s*'+z+r' +([^\n]+)',hw)[1]
 entries=re.sub(r'\(([−\d]+)\)',r'e\1',line).replace('−','-').split()
 assert len(entries)==len(masses),(isotope,entries)
 for mass,val in zip(masses,entries):models.setdefault(('HW',mass),{})[isotope]=val
un=read('un.txt')
for t,m in zip(range(15,19),['150','170','200','270']):
 part=un.split(f'Table {t}\n')[0].split(f'Table {t-1}\n')[-1]
 rows=[]
 for line in part.splitlines():
  vals=re.findall(r'\d\.\d+E[+-]\d+',line)
  if vals:rows.append(vals)
 assert len(rows)>=6 and all(len(r)==5 for r in rows[:6]),(t,rows[:6])
 values=[rows[1][4],rows[2][0],rows[2][3],rows[2][4],rows[3][0],*rows[5][1:4]]
 models['UN',m]=dict(zip(fields,values))
tk=read('tk.tsv')
valid={(r[0],r[1]) for r in [line.split('\t')for line in tk.splitlines()] if len(r)==15 and r[9].strip()=='PISN'}
for line in tk.split('#Name: J/ApJ/857/111/yields')[1].splitlines():
 v=line.split('\t')
 if tuple(v[:2]) not in valid:continue
 assert len(v)==4
 elem=re.sub(r'[^A-Za-z0-9]','',v[2])
 if elem in fields:models.setdefault(('TK'+v[0],v[1]),{})[elem]=v[3].strip()
assert len(valid)==18 and len(models)==36
out=['grid mass '+' '.join(fields)]
for (g,m),v in models.items():
 assert set(v)==set(fields) and all(Decimal(val)>=0 for val in v.values())
 out.append(' '.join([g,m]+[v[k]for k in fields]))
data=('\n'.join(out)+'\n').encode('ascii')
Path('pisn.dat').write_bytes(data)
print(len(models),len(data),hashlib.sha256(data).hexdigest())
