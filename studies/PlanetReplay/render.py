import json,csv
from pathlib import Path
def get(n):return list(csv.DictReader(open(n+'.csv')))
rows={(r['edition'],r['name']):r for r in get('followup') if r['screen']=='1' and r['kind']=='point'}
data={'split':get('splits'),'rows':[]}
for (yr,name),v in rows.items():
 q=[r for r in get('replay')if r['edition']==yr and r['name']==name]
 data['rows'].append(dict(yr=yr,name=name,ref=v['reference'],code=v['bibcode'],old=float(v['old']),now=float(v['current']),period=v['period'],date=v['pubdate'],radius=int(v['radius5']),default=int(v['default']),values={r['k']:float(r['estimate'])for r in q}))
Path('PlanetReplay.html').write_text(Path('template.html').read_text().replace('/*PAYLOAD*/',json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('<','\\u003c')))
