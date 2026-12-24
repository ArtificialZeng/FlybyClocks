from pathlib import Path as P
import hashlib
src=P(__file__).resolve().parent
p=(src/'h.txt').read_text().split('\f')[48]
rows=[]
for ln in p.split('Table 8.')[0].splitlines():
 v=ln.split()
 if len(v)==11 and v[3]==v[6]==v[9]=='±':
  rows.append(' '.join(v[i] for i in [0,1,2,4,5,7]))
assert len(rows)==31
data=('BEGIN TR02\ncenter_um delta_um h_ppm err_h b_ppm err_b\n'+'\n'.join(rows)+'\nEND TR02\n').encode()
(src/'t8.txt').write_bytes(data)
print(len(data),hashlib.sha256(data).hexdigest(),rows[:1],rows[-1:])
