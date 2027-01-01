#!/usr/bin/env python3
"""Read-only private intake for one independent form. No network and no writes.
Use a local Python 3.10+ interpreter. CLI prints status and problem codes only. Never echoes evidence, votes or notes.
"""
import argparse,re,zipfile,json,hashlib,posixpath,unicodedata,os,sys
from pathlib import Path
from xml.etree import ElementTree as E
from collections import defaultdict,Counter
BASE=Path(__file__).resolve().parent
def die(ok,msg):
 if not ok:raise ValueError(msg)
def filehash(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def digest(s):return hashlib.sha256(s.strip().replace('\r\n','\n').encode('utf-8')).hexdigest()
def norm(t):
 t=''.join(x for x in unicodedata.normalize('NFKD',t.casefold())if not unicodedata.combining(x))
 return ' '.join(re.findall(r'[^\W_]+',t))
def concatenate(n):
 if n is None:return ''
 return ''.join(t.text or '' for t in n.findall('{*}t')+[q for v in n.findall('{*}r')for q in v.findall('{*}t')])
def workbook(f):
 die(Path(f).suffix.lower()=='.xlsx','Expected an .xlsx file.')
 die(Path(f).stat().st_size<15*1024**2,'Oversized file. Review offline.')
 with zipfile.ZipFile(f)as z:
  names=z.namelist()
  die(len(names)==len(set(names))and len(names)<140 and sum(k.file_size for k in z.infolist())<42*1024**2,'Unexpected file size or structure.')
  die(all(not re.search(r'(?:vba|activex|externallink|embedding|customxml|macrosheet|oleobject|ddeLink|connections\.xml)',v,re.I)for v in names),'Active or unexpected content. Do not run this file.')
  def read(n):
   v=z.read(n);die(not re.search(br'<!ENTITY|<!DOCTYPE',v,re.I),'Unsafe XML.')
   return E.fromstring(v)
  for rel in [r for r in names if r.endswith('.rels')]:
   for q in read(rel):
    die(q.get('TargetMode','').lower()!='external'and not re.match(r'(?:[a-zA-Z]+:|//)',q.get('Target','')),'External link detected. Verify before use.')
  paths={u.get('Id'):posixpath.normpath(posixpath.join('xl',u.get('Target'))).lstrip('/') for u in read('xl/_rels/workbook.xml.rels')}
  root=read('xl/workbook.xml')
  sheets=root.findall('.//{*}sheet')
  die(len(sheets)==3 and all(v.get('state','visible')=='visible'for v in sheets)and set(v.get('name')for v in sheets)=={'Review','More','Guide'},'Sheets changed.')
  ss=[concatenate(v) for v in read('xl/sharedStrings.xml')]if'xl/sharedStrings.xml'in names else []
  out={}
  for sn in sheets:
   title=sn.get('name')
   sh=read(paths[next(v for k,v in sn.attrib.items()if k.endswith('}id'))])
   rows=defaultdict(dict);seen=set()
   for c in sh.findall('.//{*}sheetData/{*}row/{*}c'):
    ref=c.get('r','');match=re.fullmatch(r'([A-Z]+)(\d+)',ref)
    die(match and ref not in seen,'Duplicate or invalid cell reference.')
    col=match[1];i=int(match[2]);seen.add(ref)
    if c.find('{*}f')is not None:
     die((title=='Review'and((4<=i<=423 and col=='K')or ref in ['F1','J1']))or(title=='Guide'and ref=='B22'),'A response or evidence cell contains a formula.')
     continue # Status totals are never trusted or evaluated.
    kind=c.get('t');v=c.findtext('{*}v') or ''
    die(kind!='e','Spreadsheet error value.')
    val=concatenate(c.find('{*}is'))if kind=='inlineStr'else ss[int(v)]if kind=='s'else v
    if val.strip():rows[i][col]=val.strip().replace('\r\n','\n')
   out[title]=dict(rows)
  return out
def assess(wb,letter,cfg):
 base,mor,gui=wb['Review'],wb['More'],wb['Guide']
 h=cfg['rows'];fallback=cfg['options'];yn=cfg['yn']
 die(len(h)==420 and all(re.fullmatch(letter+r'\d{6}',k)for k in h),'Bad manifest.')
 die(set(i for i in base if i>=4)==set(range(4,424)),'Expected 420 review rows.')
 crows={};cont=defaultdict(list);partno=defaultdict(list)
 for i in range(4,424):
  r=base[i];code=r.get('A','')
  die(code in h and code not in crows, 'Unexpected, missing or repeated code at Review row '+str(i)+'.')
  die([digest(r.get(a,''))for a in 'BC']==h[code][:2], 'Evidence altered for '+code+'.')
  crows[code]=r
 die(set(crows)==set(h),'Incorrect form.')
 for i in sorted(s for s in mor if s>=4):
  r=mor[i];code=r.get('A','')
  die(code in h,'Unexpected continuation code at row '+str(i)+'.')
  cont[code].append((r.get('B',''),r.get('C','')));partno[code].append(r.get('D','').replace(' ',''))
 for code in h:
  die([[digest(b),digest(c)]for b,c in cont[code]]==h[code][2:],'Changed continuation for '+code+'.')
  die(partno[code]==[f'{ii+1}/{len(cont[code])}'for ii in range(len(cont[code]))],'Missing continuation line for '+code+'.')
 for j,(k,en,cn)in enumerate(cfg['attest'],15):
  row=gui.get(j,{})
  die(row.get('A')==k and norm(row.get('C',''))==norm(cn+' '+en),'Changed declaration at Guide row '+str(j)+'.')
 errors=defaultdict(list);warnings=defaultdict(list);result={}
 for code,r in crows.items():
  for col in 'DEFGHIJ':
   if not r.get(col,'').strip():errors['empty_'+col].append(code)
   elif col in fallback and r[col]not in fallback[col]:errors['invalid_'+col].append(code)
  if any(not r.get(col)for col in 'DEFGHIJ')or any(r.get(k)not in vals for k,vals in fallback.items()):continue
  choices={c:int(r[c][0])for c in 'DEHIJ'}
  for off,k in enumerate('FG'):
   z=r[k].strip()
   if z=='?':
    if choices['D']!=4:errors['question_only_for_unclear_'+k].append(code)
    continue
   if len(z)>40 or not norm(z)or re.search(r'(?i)@|https?://|www\.|\d{5,}|^[=+]',z):errors['format_'+k].append(code);continue
   evidence=r['BC'[off]]+'\n'+'\n'.join(u[off]for u in cont[code])
   words=[norm(re.sub(r'^\[\d+\]\s*','',s)) for s in evidence.splitlines()if re.match(r'^\[\d+\]',s)]
   if not any(norm(z)in txt for txt in words):warnings['check_quote_'+k].append(code)
   if len(norm(z))<2 or norm(z).isdigit():warnings['short_quote_'+k].append(code)
  note=r.get('L','')
  if len(note)>80 or re.search(r'(?i)@|https?://|www\.|\d{6,}|^[=+]',note):errors['check_note_privately'].append(code)
  if (choices['D']==4)!=(choices['E']==7):warnings['basis_review'].append(code)
  result[code]=choices
 att=[gui.get(k,{}).get('B','')for k in range(15,21)]
 for k,t in enumerate(att,15):
  if t not in yn:errors['missing_declaration'].append('B'+str(k))
  elif t!=yn[int(k>=18)]:warnings['review_disclosure_privately'].append('B'+str(k))
 role=gui.get(21,{}).get('B','')
 if role and role not in cfg['roles']:warnings['check_optional_role'].append('B21')
 return dict(complete_rows=len(result),errors=dict(errors),warnings=dict(warnings),answers=result,disclosures=att,role=role,ordered=list(crows)==list(h))
def checkbook(file,letter,folder=BASE):
 cfg=json.loads((Path(folder)/f'hashes{letter}.json').read_text(encoding='utf-8'))
 return assess(workbook(file),letter,cfg)
def summary(book):
 return {k:book[k]for k in ['complete_rows','ordered']}|{k:{v:{'n':len(x),'first_codes':x[:10]}for v,x in book[k].items()}for k in ('errors','warnings')}
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('reader',choices=['J','K']);ap.add_argument('file',type=Path)
 args=ap.parse_args()
 try:
  result=checkbook(args.file,args.reader)
  print('SHA256',filehash(args.file));print(json.dumps(summary(result),ensure_ascii=False,indent=2))
  if result['errors']:print('INCOMPLETE. Preserve original, obtain an independent correction from its reader.');return 2
  if result['warnings']:print('REVIEW. Resolve or document flags privately before analysis.');return 3
  print('STRUCTURE AND RESPONSES COMPLETE. Authenticate provenance separately.');return 0
 except ValueError as e:
  print('STOP:',str(e)if type(e)==ValueError and 'invalid literal'not in str(e)else 'Invalid workbook.');return 1
 except Exception as e:print('STOP. Unsupported or damaged workbook:',type(e).__name__);return 1
if __name__=='__main__':sys.exit(main())
