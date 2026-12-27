from pathlib import Path as P
import re,datetime as dt,collections,calendar,hashlib
leaps={dt.datetime.strptime(f'{y} {m} {z}', '%Y %b %d').date():int(b) for y,m,z,b in re.findall(r' (\d{4}) ([A-Z]{3})\s+(\d+) =JD [\d.]+\s+TAI-UTC=\s+([0-9]+)\.0+\s+S',P('tai-utc.dat').read_text())if int(y)>=1972}
assert len(leaps)==28
d=collections.defaultdict(list)
for row in P('full.dat').read_text().splitlines():
 if row.startswith('#'):continue
 a=row.split();t=dt.date(*map(int,a[:3]))
 if not dt.date(1972,1,1)<=t<=dt.date(2026,11,1):continue
 d[t.replace(day=1)].append((t.day,a[7],a[15]))
with open('utc.tsv','w') as f:
 print('# yyyymm UT1minusUTC_first_s err_first_s TAIminusUTC_s max_day max_UT1minusUTC_s max_err_any_day_s',file=f)
 for t,v in d.items():
  assert len(v)==(calendar.monthrange(t.year,t.month)[1] if t<dt.date(2026,11,1) else 1)
  ta=leaps[max(k for k in leaps if k<=t)]
  mx=max(v,key=lambda e:float(e[1]))
  print(t.strftime('%Y%m'),v[0][1],v[0][2],ta,mx[0],mx[1],max(v,key=lambda x:float(x[2]))[2],file=f)
print(len(d))
for p in ['full.dat','tai-utc.dat','utc.tsv']:
 print(p,hashlib.sha256(P(p).read_bytes()).hexdigest())
