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
Path('SR03.txt').write_text('\n'.join(rows)+'\n')
