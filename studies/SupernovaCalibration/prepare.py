"""Transcribe fixed published columns as supplied. No fits, inference or transformations of values."""
import hashlib,re,os
from pathlib import Path as P
os.chdir(P(__file__).resolve().parent)
def sha(name):return hashlib.sha256(P(name).read_bytes()).hexdigest()
def lines(name):return P(name).read_text().split('\n')
import subprocess
for filename, expected in {'2504.08921.pdf': 'ebd40291e9e74a3e934de71d0eaed8c8905d05e96bc97e3450a78a2a655276d1', 'H0/2612.05932.pdf': '56de467f50d155bbc40ec5ff545a45789b4a922b8f1d404c7b036f061c0816b4', 'H0/sn1a_calib.dat': '653317c0763677bbc96cb15eed355e13c65e94078da93d317ddab86e9a399768', 'H0/rung3_salt3.dat': 'afd2769f625e7b79f67bf6258f451cbd60401cb9c7037da0b913a9c0e4065a4d', 'H0/sn1a_cal_csp_burns.dat': 'af7138d3f9b2391b0228d82c37719f1d4100da7547baecdbb191005368c66516', 'H0/sn1a_calib_bayessn.dat': '59cec479ceabbd73dc0641fd2168a1137eb8bc81a34fb42dc1a30f5213b6932a'}.items():
 if sha(filename)!=expected:raise ValueError("Check input version: "+filename)
 if filename.endswith(".pdf"):
  subprocess.run(["pdftotext","-layout",filename,filename[:-3]+"txt"],check=True)
l=lines('2504.08921.txt')[586:621]
assert len(l)==35 and all(len(x.split())==22 for x in l)
m=lines('H0/2612.05932.txt')[1600:1639]
names=re.findall(r'(?:SN)?(?:19|20)\d{2}[a-zA-Z]+|ASASSN-14lp',' '.join(x[104:135]for x in m))
assert len(set(names))==len(names)==27
h=['BEGIN HB01','Li 2504.08921v1 / Table 3 / PDF SHA256 '+sha('2504.08921.pdf'),'idx host mu_TRGB sigma_mu SN m_Li sigma_m']
for i,x in enumerate(l,1):
 r=x.split();assert r[0]==str(i)
 h.append(' '.join(r[:2]+r[12:17]))
h+=['Dhawan 2612.05932v1 / Fig 9 labels / PDF SHA256 '+sha('H0/2612.05932.pdf'),' '.join(names),'H0DN https://github.com/StefCas789/H0DN/tree/cc0a4b9f36e65470d514f254a3c5cffa463fbd94/data']
for f in ('sn1a_calib.dat','rung3_salt3.dat','sn1a_cal_csp_burns.dat','sn1a_calib_bayessn.dat'):
 a=lines('H0/'+f)
 h+=['FILE '+f+' original SHA256 '+sha('H0/'+f),'index host SN value sigma']
 for line in a:
  if not line.strip() or line.strip().startswith('#'):continue
  fields=line.split();assert len(fields)==5,(line,fields)
  h.append(' '.join(fields))
h+=['END HB01'];P('HB01-input.txt').write_text('\n'.join(h)+'\n')
if sha('HB01-input.txt') != "4d0051c988167490ddd74c07dba5d92395c97da0c3befe75f0642dc83ea1adc9":
 raise ValueError("Extracted text differs from the study snapshot. Check Poppler layout and the original pages.")
print("Matched the study input snapshot")
