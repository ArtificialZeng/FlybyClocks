"""Compare composite groups with a single published solution. Numeric fields and limit flags must both match."""
import csv,io,gzip,re,html,collections
from pathlib import Path
from extract import cleanref,code
from follow import write
fs='pl_bmasse pl_dens pl_rade pl_orbper pl_orbeccen pl_orbsmax pl_orbincl pl_imppar pl_trandep pl_trandur'.split()
def source():
 for mode in ['ps','pscomppars']:
  items=list(csv.DictReader(open(mode+'-audit.csv')))
  assert len(items)==({'ps':40442,'pscomppars':6488}[mode])
  ss=io.StringIO();w=csv.writer(ss,lineterminator='\n')
  h=list(items[0]);w.writerow(h)
  for a in items:
   w.writerow([a[k] for k in h])
  Path(mode+'.csv.gz').write_bytes(gzip.compress(ss.getvalue().encode(),mtime=0))
def value(a,f):
 return (a[f],a[f+'lim'])
def clean(v):
 return ''if not v else ('%.10f'%float(v)).rstrip('0').rstrip('.')
def pretty(a,f):return {'1':'<','-1':'>','0':'','':''}[a[f+'lim']]+clean(a[f])if a[f]else '–'
def run():
 ps=collections.defaultdict(list)
 for x in csv.DictReader(gzip.open('ps.csv.gz','rt')):ps[x['pl_name'],x['pl_refname']].append(x)
 rows=[];split=[];co=collections.Counter()
 for a in csv.DictReader(gzip.open('pscomppars.csv.gz','rt')):
  k=a['pl_name'];g=collections.defaultdict(list)
  for f in fs:
   u=a[f+'_reflink']
   if a[f] and u and 'CALCULATED_VALUE'not in u:g[u].append(f)
  for ref,t in g.items():
   if len(t)<2:continue
   rr=ps[k,ref];assert len(rr)
   assert all(any(value(x,f)==value(a,f)for x in rr)for f in t)
   n=sum(all(value(x,f)==value(a,f) for f in t)for x in rr)
   z=dict(name=k,reference=html.unescape(cleanref(ref)),bibcode=code(ref),fields=' '.join(t),candidates=len(rr),joint=n)
   if len(rr)>1:rows.append(z)
   co['groups']+=1;co['multi']+=len(rr)>1
   if 'pl_bmasse'in t and 'pl_dens'in t:co['md']+=1
   if n:continue
   details={**z,'composite':' | '.join(pretty(a,f) for f in t)}
   for i in range(3):details['option'+str(i+1)]=' | '.join(pretty(x,f) for f in t) if (x:=rr[i]if i<len(rr)else None) else ''
   split.append(details)
 print('groups',co,'unmatched',len(split))
 write('splits',split);write('multiple',rows)
if __name__=='__main__':
 import sys
 if '--raw'in sys.argv:source()
 run()
