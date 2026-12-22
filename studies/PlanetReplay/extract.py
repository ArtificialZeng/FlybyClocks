"""Recover public input extracts. Provide the four raw downloads locally in this directory."""
import csv,hashlib,gzip,io,re,sys
from pathlib import Path
import urllib.parse
def table(name):
 f=Path(name+'.csv');want=hashes[name]
 assert hashlib.sha256(f.read_bytes()).hexdigest()==want,name+' raw file changed'
 with f.open(encoding='utf-8-sig') as fd:return list(csv.DictReader(row for row in fd if not row.startswith('#')))
def cleanref(s):
 z=re.search(r'>([^<>]+)</a>',s)
 return z[1].strip()if z else s.strip()
def code(s):
 t=re.search(r'/abs/([^/ ]+)',s)
 return t[1]if t else ''
def pack(name,h,rows):
 s=io.StringIO();w=csv.writer(s,lineterminator='\n');w.writerow(h);w.writerows(rows)
 Path(name+'.csv.gz').write_bytes(gzip.compress(s.getvalue().encode(),mtime=0))
hashes={r['name']:r['sha256']for r in csv.DictReader(open('inputs.csv'))}
cols='pl_name hostname pl_orbper pl_rade pl_radelim pl_bmasse pl_bmasselim pl_bmassprov pl_bmasseerr1 pl_bmasseerr2'.split()
if __name__=='__main__':
 out=[]
 for tag,file,n in [('2022','v8',5211),('2023','v12',5338),('2026','composite',6488)]:
  a=table(file);assert len(a)==len(set(t['pl_name']for t in a))==n
  for t in sorted(a,key=lambda t:t['pl_name']):
   s=t.get('pl_bmasse_reflink','');r=t.get('pl_rade_reflink','')
   out.append([tag]+[t[k]for k in cols]+[cleanref(s),code(s),int('CALCULATED_VALUE'in s),int('CALCULATED_VALUE'in r)])
 pack('catalogs',['edition']+cols+['reference','bibcode','mcalc','rcalc'],out)
 refs=table('references');assert len(refs)==40442
 assert {t['pl_name']for t in refs}=={t['pl_name']for t in a}
 h='pl_name pl_bmasse pl_bmasselim pl_bmassprov pl_bmasseerr1 pl_bmasseerr2 pl_pubdate default_flag'.split()
 pack('papers',h+['reference','bibcode'],sorted([t[k]for k in h]+[cleanref(t['pl_refname']),code(t['pl_refname'])] for t in refs if t['pl_bmasse']))
