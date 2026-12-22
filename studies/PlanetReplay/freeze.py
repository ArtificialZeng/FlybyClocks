"""Make an unregistered local baseline for future comparisons. No live catalogue calls."""
from follow import read,write
from decimal import Decimal as D
from collections import Counter
from statistics import median
from math import log
new=[x for x in read('catalogs')if x['edition']=='2026' and x['pl_bmassprov']=='M-R relationship']
pre=Counter(x['pl_name']for x in read('papers'))
assert len(new)==3037
ok=[x for x in new if not pre[x['pl_name']] and D(x['pl_orbper']or 0)>0 and D(x['pl_rade']or 0)>0 and x['pl_radelim']==x['pl_bmasselim']=='0']
pool=[(x['hostname'],log(float(x['pl_rade'])),D(x['pl_bmasse'])) for x in new if x['pl_radelim']==x['pl_bmasselim']=='0']
res=[]
for x in ok:
 h=x['hostname'];r=log(float(x['pl_rade']))
 t=sorted((abs(v-r),m)for host,v,m in pool if host!=h);a=[k for d,k in t if d<=t[8][0]+1e-12]
 res.append(dict(name=x['pl_name'],host=h,period_days=x['pl_orbper'],radius_earth=x['pl_rade'],catalog_mass=x['pl_bmasse'],lookup_mass=median(a),n=len(a)))
write('future',res)
print(len(new),sum(pre[x['pl_name']]>0 for x in new),len(res),len(set(r['host']for r in res)))
