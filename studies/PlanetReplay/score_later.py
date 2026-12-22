"""Check the fixed December 2026 lookup against a future full PS export, without fitting anything."""
import argparse,csv,hashlib,sys
from pathlib import Path
from decimal import Decimal as D
from collections import defaultdict
fields='pl_name pl_bmasse pl_bmasselim pl_bmassprov pl_pubdate pl_orbper pl_refname default_flag'.split()
def mark(x,rows):
 def usable(r):
  return r['default_flag']=='1' and r['pl_bmassprov']=='Mass' and r['pl_bmasselim']=='0' and D(r['pl_bmasse']or 0)>0 and len(r['pl_pubdate'])==7 and r['pl_pubdate']>'2026-12'and abs(D(r['pl_orbper']or 0)-D(x['period_days']))*100<=D(x['period_days'])
 match=[r for r in rows if usable(r)]
 if len(match)!=1:return None
 a=match[0];v=D(a['pl_bmasse'])
 return [x['name'],a['pl_pubdate'],a['pl_bmasse'],x['lookup_mass'],int(abs(D(x['lookup_mass'])-v)*10<=v),a['pl_refname']]
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('ps',help='Complete PS CSV, fields listed in README')
 args=parser.parse_args()
 assert hashlib.sha256(Path('future.csv').read_bytes()).hexdigest()=='3bda7a47dae483d5d7f15cc50f184cd6a436c7aa3e5d51b2db5497b44bfdc99c'
 refs=defaultdict(list)
 with open(args.ps,encoding='utf-8-sig')as f:
  rows=csv.DictReader(x for x in f if not x.startswith('#'));assert set(fields)<=set(rows.fieldnames)
  for a in rows:refs[a['pl_name']].append(a)
 old=list(csv.DictReader(open('future.csv')))
 out=[m for x in old if (m:=mark(x,refs[x['name']]))is not None]
 w=csv.writer(sys.stdout);w.writerow('name pubdate paper_mass lookup_mass within10 reference'.split());w.writerows(out)
 print('Eligible',len(out),'of',len(old),'Within 10%',sum(x[4]for x in out),file=sys.stderr)
if __name__=='__main__':main()
