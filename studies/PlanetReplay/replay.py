"""A simple radius-only catalogue lookup. All neighbours belong to other host systems."""
import statistics as stats,math
from follow import read,write
import csv
a=read('catalogs')
cases=list(csv.DictReader(open('followup.csv')))
summary=[];out=[]
for ed in ['2022','2023']:
 rows=[x for x in a if x['edition']==ed and x['pl_bmassprov']=='M-R relationship' and x['pl_radelim']==x['pl_bmasselim']=='0' and float(x['pl_rade'])>0 and float(x['pl_bmasse'])>0]
 names={x['pl_name']:x for x in rows}
 for k in [1,5,9,21]:
  q=[]
  for r in cases:
   if r['edition']!=ed or r['screen']!='1'or r['kind']!='point':continue
   v=names[r['name']]
   d=sorted((abs(math.log(float(x['pl_rade'])/float(v['pl_rade']))),float(x['pl_bmasse'])) for x in rows if x['hostname']!=v['hostname'])
   t=d[k-1][0];m=[v for z,v in d if z<=t+1.e-12]
   y=stats.median(m);o=float(r['old']);n=float(r['current'])
   q.append(dict(edition=ed,k=k,name=r['name'],host=r['host'],n=len(m),estimate=round(y,9),old=o,current=n,old10=int(abs(y-o)<=.1*o+1.e-11),current10=int(abs(y-n)<=.1*n+1.e-11),old2=int(y>2*o or o>2*y),current2=int(y>2*n or n>2*y),old_ape=round(abs(y/o-1)*100,6),current_ape=round(abs(y/n-1)*100,6)))
  out+=q
  summary.append(dict(edition=ed,k=k,n=len(q),**{key:sum(x[key]for x in q)for key in ['old10','current10','old2','current2']},**{key:stats.median(x[key]for x in q)for key in ['old_ape','current_ape']}))
write('replay',out);write('replay_summary',summary)
