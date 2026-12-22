"""Hold out the full test set and vary the catalogue screens."""
import csv,statistics as st
from follow import read,write
data=read('catalogs')
f=list(csv.DictReader(open('followup.csv')))
z=list(csv.DictReader(open('replay.csv')))
excluded={x['name']for x in csv.DictReader(open('splits.csv'))}
res=[]
for ed in ['2022','2023']:
 old={x['pl_name']:x for x in data if x['edition']==ed}
 g=[r for r in f if r['edition']==ed and r['screen']=='1'and r['kind']=='point']
 hosts={old[r['name']]['hostname']for r in g}|{r['host']for r in g}
 src=[(float(x['pl_rade']),float(x['pl_bmasse']))for x in old.values()if x['pl_bmassprov']=='M-R relationship'and x['pl_radelim']==x['pl_bmasselim']=='0' and x['hostname']not in hosts]
 assert not any(not a or not b for a,b in src)
 for label,rows in [('baseline',g),('all_test_hosts_removed',g),('also_remove_equal_radii',g),('same_radius_5pct',[x for x in g if x['radius5']=='1']),('ps_default',[x for x in g if x['default']=='1']),('omit_ofir',[x for x in g if x['bibcode']!='2025AJ....169...90O']),('omit_split',[x for x in g if x['name']not in excluded])]:
  hits=[]
  for x in rows:
   o=float(x['old']);n=float(x['current']);rad=float(x['old_radius'])
   y=float(next(a['estimate']for a in z if a['edition']==ed and a['name']==x['name'] and a['k']=='9'))
   if label in ('all_test_hosts_removed','also_remove_equal_radii'):
    d=sorted((max(r/rad,rad/r),m)for r,m in src if label!='also_remove_equal_radii'or r!=rad)
    y=st.median([m for q,m in d if q<=d[8][0]+1e-12])
   hits.append([abs(y/m-1)<=t+1e-12 for t in [.10,.20,.50]for m in (o,n)])
  res.append(dict(edition=ed,scope=label,n=len(rows),**{k:sum(v) for k,v in zip('old10 now10 old20 now20 old50 now50'.split(),zip(*hits))}))
write('controls',res)
