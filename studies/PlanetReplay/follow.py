"""Trace names across frozen NASA Exoplanet Archive exports. No third-party modules."""
from decimal import Decimal as D
from collections import Counter,defaultdict
from itertools import groupby
import csv,gzip,statistics,html
def read(name):
 with gzip.open(name+'.csv.gz','rt') as f:return list(csv.DictReader(f))
def write(name,rows):
 with open(name+'.csv','w') as f:
  w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
def val(r,k):return D(r['pl_'+k]or 0)
def fl(r):return r['pl_bmasse']and r['pl_bmassprov']=='Mass'and r['pl_bmasselim']in ['0','1']
def close(a,b,f,x):
 return int(val(a,f)>0 and val(b,f)>0 and abs(val(b,f)-val(a,f))*100<=val(a,f)*x)
def fmt(q):return ('%.6f'%q).rstrip('0').rstrip('.')
def analyze():
 db=defaultdict(dict);refs=defaultdict(list)
 for r in read('catalogs'):db[r['edition']][r['pl_name']]=r
 cur=db['2026']
 for r in read('papers'):refs[r['pl_name']].append(r)
 pairs=[];summ=[];samples=[];flows=[]
 for cut in ['2022-11','2023-04']:
  yr=cut[:4];old=db[yr];flow=Counter()
  for k,x in old.items():
   if x['pl_bmassprov']!='M-R relationship':continue
   a=cur.get(k)
   if not a:flow['no_exact_name']+=1;continue
   if not fl(a):flow['formula' if a['pl_bmassprov']=='M-R relationship' else 'other']+=1;continue
   j='upper' if a['pl_bmasselim']=='1'else 'point';flow[j]+=1
   candidates=[r for r in refs[k]if all(a[z]==r[z]for z in ('reference','bibcode','pl_bmasse','pl_bmassprov','pl_bmasselim','pl_bmasseerr1','pl_bmasseerr2'))]
   assert len(candidates)==1,(k,candidates)
   r=candidates[0];date=r['pl_pubdate'];assert len(date)==7
   prior=[u for u in refs[k]if not u['pl_pubdate']or u['pl_pubdate']<=cut]
   m=val(x,'bmasse');n=val(a,'bmasse');assert m>0 and n>0
   quality=bool(a['pl_bmasseerr1']and a['pl_bmasseerr2']and val(a,'bmasseerr1')>0 and val(a,'bmasseerr2')<0)
   lo=n+val(a,'bmasseerr2');hi=n+val(a,'bmasseerr1')
   p=close(x,a,'orbper',1);rad=close(x,a,'rade',5)
   e=int(date>cut and p and not prior)
   pairs.append(dict(edition=yr,name=k,host=a['hostname'],kind=j,old=fmt(m),current=fmt(n),ratio=fmt(n/m),gt2=int(m>2*n or (j=='point'and n>2*m)),gt3=int(m>3*n or (j=='point' and n>3*m)),gt5=int(m>5*n or(j=='point'and n>5*m)),error_low=fmt(lo)if quality else '',error_high=fmt(hi)if quality else '',interval2=int(lo>2*m or hi*2<m)if quality else '',period1=p,radius5=rad,previous=len(prior),later=int(date>cut),screen=e,pubdate=date,reference=html.unescape(a['reference']),bibcode=a['bibcode'],default=r['default_flag'],old_period=x['pl_orbper'],period=a['pl_orbper'],old_radius=x['pl_rade'],radius=a['pl_rade']))
  flows.append(dict(edition=yr,start=sum(flow.values()),**{t:flow[t]for t in ['formula','point','upper','other','no_exact_name']}))
  for kind in ['point','upper']:
   base=[r for r in pairs if r['edition']==yr and r['kind']==kind]
   for desc,pred in [('all',lambda x:True),('later',lambda x:x['later']),('screen',lambda x:x['screen']),('stable_radius',lambda x:x['screen']and x['radius5']),('without_Ofir',lambda x:x['screen']and '2025AJ....169...90O'!=x['bibcode']),('default',lambda x:x['screen']and x['default']=='1'),('without_split',lambda x:x['screen']and x['name']not in split)]:
    g=[x for x in base if pred(x)]
    if not g:continue
    h=Counter(x['host'] for x in g);q=Counter(x['reference']for x in g)
    z=dict(edition=yr,kind=kind,scope=desc,n=len(g),hosts=len(h),refs=len(q),gt2=sum(x['gt2']for x in g),gt3=sum(x['gt3']for x in g),gt5=sum(x['gt5']for x in g),over=sum(D(x['old'])>2*D(x['current'])for x in g),interval_n=sum(x['interval2']!=''for x in g),interval2=sum(x['interval2']==1 for x in g))
    summ.append(z)
    if desc=='screen':
     for key in ['host','reference']:
      for label in sorted(set(x[key] for x in g)):
       rest=[x for x in g if x[key]!=label]
       samples.append(dict(edition=yr,kind=kind,drop=key,label=label,n=len(rest),gt2=sum(x['gt2'] for x in rest)))
 write('flows',flows);write('followup',pairs);write('sensitivity',summ);write('omissions',samples)
 for a in flows:print(a)
 for g in summ:
  if g['scope'] in ['screen','later','without_Ofir','all']:print(*g.values())
 for kind in ['point','upper']:
  t=[x['gt2']/x['n'] for x in samples if x['kind']==kind and x['edition']=='2022'and x['drop']=='reference'];print(kind,'drop a paper',min(t),max(t))
if __name__=='__main__':
 split={r['name']for r in csv.DictReader(open('splits.csv'))}
 analyze()
