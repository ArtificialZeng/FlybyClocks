"""Independent cross-check. SQL anti-joins on values and limits without using the group builder."""
import csv,gzip,sqlite3,collections,sys,hashlib
from pathlib import Path
def table(k):
 fn=Path(k+'.csv.gz')
 return list(csv.DictReader(gzip.open(fn,'rt') if fn.is_file() else open(k+'.csv')))
f='pl_bmasse pl_dens pl_rade pl_orbper pl_orbeccen pl_orbsmax pl_orbincl pl_imppar pl_trandep pl_trandur'.split()
db=sqlite3.connect(':memory:')
db.executescript('CREATE TABLE a(n,r,k,v REAL,l);CREATE TABLE b(i,n,r,k,v REAL,l);')
ps=table('ps');c=table('pscomppars');assert(len(c),len(ps))==(6488,40442)
db.executemany('insert into a values(?,?,?,?,?)',((x['pl_name'],x[k+'_reflink'],k,x[k],x[k+'lim'])for x in c for k in f if x[k]and x[k+'_reflink']and 'CALCULATED'not in x[k+'_reflink']))
db.executemany('insert into b values(?,?,?,?,?,?)',((i,x['pl_name'],x['pl_refname'],k,x[k],x[k+'lim'])for i,x in enumerate(ps) for k in f))
db.execute('create index sol on b(n,r,k,v,l)')
assert db.execute('select count(*) from a left join b using(n,r,k,v,l) where i is null').fetchone()==(0,)
db.execute('create index names on a(n,r)')
groups='select n,r from a group by n,r having count(*)>1'
assert len(db.execute(groups).fetchall())==10060
missing=db.execute(groups+''' except select a.n,a.r from a join b using(n,r,k,v,l) group by a.n,a.r,b.i having count(*)=(select count(*) from a a2 where a2.n=a.n and a2.r=a.r)''').fetchall()
assert len(missing)==11 and sorted(x[0] for x in missing)==sorted(x['name']for x in table('splits'))
assert len(db.execute('select n,r from (select distinct n,r,i from b) group by n,r having count(*)>1 intersect '+groups).fetchall())==237
d=collections.defaultdict(dict)
for r in table('catalogs'):d[r['edition']][r['pl_name']]=r
for x in c:
 a=d['2026'][x['pl_name']]
 for k in ['pl_bmasse','pl_rade']:
  assert x[k]==a[k]and x[k+'lim']==a[k+'lim']
valid=[x for x in d['2026'].values()if x['pl_bmasselim']==x['pl_radelim']=='0' and float(x['pl_rade'])>0 and float(x['pl_bmasse'])>0]
print('P01 all pairs, M from R, R from M, neither',len(valid),sum(int(x['mcalc'])for x in valid),sum(int(x['rcalc'])for x in valid),sum(x['mcalc']==x['rcalc']=='0'for x in valid))
for x in valid:assert (x['mcalc']=='1')==(x['pl_bmassprov']=='M-R relationship') and x['mcalc']+x['rcalc']!='11'
for g in (valid,[x for x in valid if .8<=float(x['pl_rade'])<=1.25],[x for x in valid if .8<=float(x['pl_rade'])<=1.25 and .5<=float(x['pl_bmasse'])<=2]):
 print('calc',sum(int(x['mcalc'])+int(x['rcalc'])for x in g),len(g))
R=collections.defaultdict(list)
for r in table('papers'):R[r['pl_name']].append(r)
for ed,dt in [('2022','2022-11'),('2023','2023-04')]:
 for label,lim in [('point','0'),('upper','1')]:
  q=[];tot=0
  for k,x in d[ed].items():
   if x['pl_bmassprov']!='M-R relationship' or k not in d['2026']:continue
   y=d['2026'][k]
   if y['pl_bmassprov']!='Mass'or y['pl_bmasselim']!=lim:continue
   tot+=1
   if not x['pl_orbper'] or not y['pl_orbper'] or not .99<=float(y['pl_orbper'])/float(x['pl_orbper'])<=1.01:continue
   if min(r['pl_pubdate']for r in R[k])<=dt:continue
   q.append((k,float(y['pl_bmasse'])/float(x['pl_bmasse'])))
  allp=[r for r in table('followup') if r['edition']==ed and r['kind']==label];sel=[r for r in allp if r['screen']=='1']
  assert tot==len(allp)and sorted(x[0] for x in q)==sorted(r['name']for r in sel)
  assert sorted(k for k,n in q if n<.5 or (label=='point'and n>2))==sorted(r['name']for r in sel if r['gt2']=='1')
  print(ed,label,tot,len(q),sum(int(r['gt2'])for r in sel))
if '--raw'in sys.argv:
 for r in table('inputs'):assert hashlib.sha256(Path(r['name']+'.csv').read_bytes()).hexdigest()==r['sha256']
 other=table('composite');byname={x['pl_name']:x for x in other}
 assert all(x[k+t]==byname[x['pl_name']][k+t] for x in c for k in ['pl_bmasse','pl_rade','pl_dens']for t in ('','lim','_reflink'))
 print('Repeated queries agree across mass, density, radius and their references and limits.')
print('Verified 11 splits in 10,060 groups from 6,488 planets, 40,442 PS rows.')
for e in ['2022','2023']:
 a=[r for r in table('followup')if r['edition']==e and r['kind']=='point'];g=collections.defaultdict(list)
 for r in a:g[r['host']].append(r)
 h=[v for v in g.values()if len(v)>1]
 print('group',e,len(g),len(h),sum(map(len,h)),sum(len(set(float(x['ratio'])>1 for x in v))==1 for v in h))
# Verify the 9-neighbour score with a distance ratio instead of logarithms.
from statistics import median
from decimal import Decimal as D
for ed in ['2022','2023']:
 replay=[x for x in table('replay') if x['edition']==ed and x['k']=='9']
 source=d[ed];hit=[0,0];exclude=[]
 pool=[(x['hostname'],float(x['pl_rade']),float(x['pl_bmasse']))for x in source.values()if x['pl_bmassprov']=='M-R relationship'and x['pl_radelim']==x['pl_bmasselim']=='0']
 for r in replay:
  z=source[r['name']];v=float(z['pl_rade']);n=sorted((max(q/v,v/q),m) for h,q,m in pool if h!=z['hostname'])
  m=D(str(median([mass for dis,mass in n if dis<=n[8][0]+1e-12])))
  assert abs(m-D(r['estimate']))<D('.0000001')
  for j,y in enumerate([D(z['pl_bmasse']),D(d['2026'][r['name']]['pl_bmasse'])]):
   if abs(m-y)*10<=y:hit[j]+=1
  if r['name'] not in [x['name']for x in table('splits')]:exclude.append(r)
 assert hit==([50,5] if ed=='2022' else [54,6])
 print(ed,'same-planet scores',hit,'excluding mixed rows',len(exclude),sum(int(x['current10'])for x in exclude))
from score_later import mark,fields
a=table('future')
assert len(a)==3037 and len(set(x['host'] for x in a))==2374
assert {x['name']for x in a}=={x['pl_name']for x in d['2026'].values()if x['mcalc']=='1'}
assert not {x['name']for x in a}&set(R)
# Unit tests use an invented row in memory, never part of the analysis.
ex=dict(name='fixture',period_days='10',lookup_mass='11')
test=dict(zip(fields,['fixture','10','0','Mass','2027-01','10.1','test','1']))
assert mark(ex,[test])[4]==1 and mark(ex,[test,test])is None
for field,bad in [('pl_bmasselim','1'),('pl_bmassprov','Msini'),('pl_pubdate','2026-12'),('pl_orbper','9.89'),('default_flag','0')]:
 assert mark(ex,[{**test,field:bad}])is None
print('Future cohort checked. No later outcomes evaluated.')
