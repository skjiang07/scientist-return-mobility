"""Generate both periods' institutional evidence without focal identities, database labels or prior answers."""
from src29 import *
import math,collections,hashlib,functools
def jwrite(f,x):
 f.write_text(json.dumps(x,ensure_ascii=False,indent=1,default=lambda z:z.item())+'\n')
def norm(s):
 return re.sub(r'\s+',' ',s).strip(" ,/;?.:()[]{}\"\\|#~*-_+!=>$^•")
def pindex(nm,co):
 d={}
 for i,n in nm.items():
  m=set(namebits(n).values())
  terms=token(n).split()
  if len(terms)>=2:
   if max(map(len,terms))>=4:
    m.update({''.join(t[0] for t in terms[:-1])+' '+terms[-1],terms[-1]+' '+''.join(t[0]for t in terms[:-1]),' '.join(t[0]for t in terms[:-1])+' '+terms[-1],terms[-1]+' '+' '.join(t[0]for t in terms[:-1])})
  for j in co.get(i,[]):
   for lab,s in namebits(j).items():
    if lab.startswith(('ini','fin')):continue
    if len(s.replace(' ',''))>=6:m.add(s)
  g=collections.defaultdict(list)
  for s in sorted(m,key=lambda c:(-len(c.split()),c)):
   parts=s.split()
   if len(parts)>1:g[parts[0]].append(parts)
  d[i]=g
 return d
def redact(s,d):
 # Mask by token offsets, working on NFC text. Do not apply a spelling dictionary.
 for _ in range(5):
  toks=list(re.finditer(r'[^\W_]+',s))
  v=[token(t[0])for t in toks]
  hits=[]
  for j,t in enumerate(v):
   if t not in d:continue
   for e in d[t]:
    if v[j:j+len(e)]==e:
     hits.append((toks[j].start(),toks[j+len(e)-1].end()));break
  if not hits:return s
  start=0;z=[]
  for l,r in hits:
   if l>=start:z.append(s[start:l]);z.append(' ')
   start=max(r,start)
  z.append(s[start:]);s=''.join(z)
 return s
org=re.compile(r'(?i)\b(?:univ\w*|instit\w*|college|hosp\w*|h[oô]pit\w*|klinik\w*|lab\w*|medic\w*|unit|school|health|foundation|division|depart\w*|dept|center|centre|centro|facult\w*|sciences?|tecnol\w*|academ\w*|association|technol\w*|company|corp\w*|research|cnrs|inserm|cnr|csic|medical|korea|graduate|osped\w*|recherche|dipart\w*|fakult\w*|polytech\w*|d[ée]part\w*|labs?|inc|gmt|gmbh|ltd)\b|大学|研究所|中心|学院|医院|Universit[äa]t')
post=re.compile(r'(?i)\b(?:p\.?\s*o\.?\s*(?:box|drawer)|post(?:al)?(?:bus|fach| box)|box|case postale|cedex|apartado|caixa postal|privat(?:e|er) bag|mail stop)\b[\s:\-\d./]*')
street=re.compile(r'(?i)\b(?:streets?|street|road|rd\.?|boulevard|boul\.?|blvd\.?|avenue|avenida|avda\.?|ave\.?|av\.|alameda|rua|rue|viale|via|plaza|piazza|calle|carrer|cours|route|highway|drive|lane|parkway|pkwy|postfach|strasse|straße|platz|allee|sokak|sok\.?|square|fax|floor|suite|room|postal code|postcode|zipcode|ste\.?|edificio)\b|\w+(?:strasse|straße|weg|gasse|str\.|platz|laan|guertel|gürtel)\b|\b\d+\s+\w+.*\b(?:st|ln|dr|wy)\b')
badword=re.compile(r'(?i)\b(?:correspond(?:ence|ing|ent)|authors?|orcid|email|e[- ]mail|fax|phone|contact|telephone|mobile|e-mail|internet|https?|www|editorial|author\s+information|postdoc\w*|professor|assistant professor|prof\.|student|lecturer|fellow|emeritus|ph\.?\s?d\.?|m\.?d\.?,|dphil|associate professor|present address|current address|support(?:ed)? by)\b|[\w.+-]+@')
leak={ 'email':r'@|(?i:\b(?:e[- ]?mail|electronic address|mailto|correspondence|contact|corresponding)\b)','web':r'(?i)\b(?:https?|www|orcid|openalex|researchgate)\b|(?:\w+\.)(?:edu|net|com|ac\.\w+|org)\b', 'id':r'(?i)\b(?:doi\b|[AWI]\d{7,}|10\.\d{4,}/)|\d{4}-\d{4}', 'contact':r'(?i)\b(?:telephone|fax|phone|mobile|cellphone|tel[.: ]+\s*\d|authors?)\b|(?:\d[ .()\-/]*){5,}', 'status':r'(?i)\b(?:ph\.?\s?d|prof\.?|professor|student|assistant professor|is with|are with|address for|contact|editorial|fellow|reader)\b','unsafe':r'[#@<>{}\[\]\x00-\x1f]|^[=+\-\x27]'}
def check(s):
 return [k for k,p in leak.items()if re.search(p,s)]
def cleanse(t,d):
 s=unicodedata.normalize('NFC',t)
 s=re.sub(r'[\x00-\x1f\u200b\u200e\ufeff\ue000-\uf8ff]|#TAB#|\*|†|‡|§|∥',' ',s)
 if re.match(r'(?i)\s*(?:acknowledg\w+|disclosures?|financial|conclusions?|materials? and methods?|funding|contributions?|references?|copyright|no (?:grants?|funding|funds|benefits)|affiliation unavailable)\b',s):return ''
 s=re.sub(r'(?i)https?://\S+|www\.\S+|\b(?:[a-z\d.-]+\.)+(?:edu|net|org|com|ac\.[a-z]+)\b\S*',' ',s)
 s=re.sub(r'(?i)\b(?:e[- ]?mail|e[- ]?mail address|electronic address|correspond(?:ent|ence|ing)\s+(?:author|to)|contact(?:\s+author)?)\b\s*(?:is\s*)?:?[^,;]*@[^,; ]+',' ',s)
 s=re.sub(r'[^\s,;@()]*\s*@\s*[^\s,;@()]+',' ',s)
 s=re.sub(r'(?i)(?:\b(?:tel|fax|phone|telephone|mobile)\b\.?\s*(?:no\.?)?\s*:?[*\s]*[+(\d])[\d\s.()/+-]{3,}',' ',s)
 s=re.sub(r'(?i)^.{0,160}?\b(?:is|are|was|were)\s+(?:with|at|affiliated with|from)\s+(?:the\s+)?','',s)
 s=re.sub(r'(?i)(?:\bdoi\s*:?\s*|10\.\d{4,}/|orcid)[^\s,]*',' ',s)
 s=re.sub(r'(?i)\b(?:present|current|author\'?s?|author affiliation|institutional|return|electronic|permanent)\s+(?:affiliations?|address)\s*:?\s*|\b(?:address|affiliation)s?\s*:',' ',s)
 s=redact(s,d)
 s=re.sub(r'(?i)\b(?:and|who)\s+(?:is|was)\s+(?:an?\s+)?.*$',lambda m:' '+m[0][org.search(m[0]).start():] if org.search(m[0]) else '',s)
 s=re.sub(r'(?i)^.{0,30}?\b(?:is|was)\s+an?\s+.{0,70}?\b(?:at|in|from)\s+(?:the\s+)?','',s)
 s=re.sub(r'(?i)\b(?:these authors|author contributions?|the authors|conflict of interest|conflicts of interest|no (?:grant|funds|funding|benefits)|funding for|this work|these (?:studies|data)|disclosures?|we thank)\b.*$','',s)
 s=re.sub(r'(?i)\b(?:grant support|contributed equally|a grant (?:of|to|from)|no funding|received (?:a|an|from|for)|supported by|received support).*$',r'',s)
 s=re.sub(r'(?i)\((?:[a-z]\.?\s*){1,3}(?:[,; /&]+(?:[a-z]\.?\s*){1,4})+\)',' ',s)
 # Keep square-bracketed institutions but suppress short initials and address indices.
 s=re.sub(r'\[([^\]]{1,350})\]',lambda m:' '+m[1]+' ' if org.search(m[1]) or re.search(r'^[A-ZÀ-Ý][a-zà-ÿ]{2,} [A-ZÀ-Ý][a-zà-ÿ]{2,} [A-ZÀ-Ý][a-zà-ÿ]{2,}, .{2,20}, .{2,15}$',m[1]) or re.search(r'(?i)college|polytechnic|hospital|school|health|university|education|ltd|sciences|medical|technology|national|academy|clinic',m[1]) else ' ',s)
 s=re.sub(r'(?<!\d)\d{3,}(?!\d)',' ',s)
 s=re.sub(r'(?:[({\[])([^])}]{1,290})(?:[)}\]])',lambda m:' '+m[1]+' ' if org.search(m[1]) or re.fullmatch(r'[A-ZÀ-Ý]{3,}(?:[- ]?[A-ZÀ-Ý]{2,}){0,3}',m[1].strip()) or re.search(r'(?i)\b(?:formerly|renamed|part of|known as|branch|campus|division|campus|gmbh)\b',m[1])else ' ',s)
 s=re.sub(r'^(?:[a-z]\s*[.)]\s*|\d+(?:[a-z](?=\s))?\s*[\s.:]*|[Ff]rom (?:the )?)','',s)
 s=re.sub(r'\b[a-zA-Z]\d[a-zA-Z]\s*\d[a-zA-Z]\d\b|\b[A-Z]{1,2}\d{1,2}[A-Z]?\s*\d[A-Z]{2}\b|\b\d{4}\s+[A-Z]{2}\b|\b[A-Z]{1,2}[- ]?\d{4,6}\b',' ',s)
 s=re.sub(r'[{}\[\]<>~#@*|=()_]+',' ',s)
 parts=[]
 for x in re.split(r'[,;]|\s+/\s+|(?:\s+[–—]\s+)',s):
  x=x.strip()
  if not x:continue
  y=post.sub(' ',x)
  a=street.search(y);b=badword.search(y)
  if a:
   if not org.search(y):continue
   if org.search(y[:a.start()]):
    # Preserve organisation names, avoid deleting an institution called X Street Hospital.
    tail=re.search(r'(?:\s+\d{1,4}\s+|\s+-\s+|(?:\s*[:/]\s*))[^,]{0,48}$',y[:a.start()])
    if not org.search(y[a.end():]):y=y[:tail.start() if tail and org.search(y[:tail.start()])else a.start()]
   elif re.match(r'(?i)\s*(?:\d|rue\b|avenue\b|via\b|road\b|blvd\b)',y):y=y[a.end():]
  b=badword.search(y)
  if b:
   if not org.search(y):continue
   left=y[:b.start()];right=y[b.end():];n=org.search(right)
   if org.search(left)and not n:y=left
   elif n and not org.search(left):y=right[n.start():]
   else:y=badword.sub(' ',y)
  y=re.sub(r'(?i)\b(?:the\s+)?(?:authors?|prof(?:essor)?s?|contact|contact person|fax|telephone|phone|e[- ]?mail|authors\'?|corresponding|address(?:es)?|electronic address|email|date|postal code|at the following address|affiliation|mail stop)\b',' ',y)
  y=re.sub(r'(?i)\b(?:ph\.?\s?d|d\.?phil|m\.?sc|m\.?p\.?h|m\.?b\.?b\.?s)\.?\b|(?i:\bMD\b)(?!\s*$)',' ',y)
  y=re.sub(r'(?i)\b(?:Dr|Prof)\.\s+(?=\w+[ ]\w+)',' ',y)
  y=re.sub(r'(?i)\b(?:tel\.?[:\s]+)(?!aviv|hai|hashomer|abib|av[ií]v)\b',' ',y)
  y=re.sub(r'(?<![A-Za-z])(?:[A-Za-z]{1,2}[- ]?)?(?:\d{3,}|\d+[-./ ]\d+)(?:[- ./]*\d+)*(?:-[A-Za-z]+)?\b',' ',y)
  y=re.sub(r'(?<![A-Za-z])\d{1,2}\b(?!(?:st|nd|rd|th)|\s*(?:hospital|universit\w*|department|institute|school|surger\w*))',' ',y,flags=re.I)
  y=re.sub(r'[\d./\s\-]*\d[\d./\s\-]*$',lambda m:m[0] if org.search(y) and len(m[0].strip())<=2 else ' ',y)
  y=re.sub(r'\s+([.,])',r'\1',y)
  y=norm(y)
  if re.search(r'(?i)\b(?:received|disclosure|financial|grants?|funding|support(?:ed)?|these|we|his|he|she|their|his|her|article|contributed|advisory|this (?:paper|work)|the paper|all authors|interests|benefits|conflict|resident|consultant|consulting|scientist|director|manager|lecturer|associate professor|opinions?|herein)\b',y) and not org.search(y):continue
  y=re.sub(r'(?i)\b(?:was|are|were|is|his|her|their|she|he)\b','',y)
  y=re.sub(r'\b([A-Z])\.\s*[A-Z]\.\s*[,;]*\s*$','',y)
  y=norm(y)
  if not y or len(token(y).replace(' ',''))<2:continue
  if re.fullmatch(r'(?i)(?:and|the|from|of|also|usa?;?|is|was|were|tel|it|an|in|from the|at|with|dr|from|by|to|as|are|or|for|with the|de|di|du|und|mr)\.?',y) and y.lower() not in ['usa','us','it']:continue
  if re.fullmatch(r'(?:[A-Z]\.\s*)+[A-Z]?',y)and token(y) not in ['u s a','u k']:continue
  if re.match(r'^[A-Z]\.\s*[A-Z]\.?\s*\w+\s*$',y) and not org.search(y):continue
  if re.match(r'(?i)^(?:\w+\s+){0,2}(?:professor|student|MD PhD|M\.D\.\s+|associate professor|PhD|research fellow)\b',y):continue
  if check(y):continue
  if not parts or token(y)!=token(parts[-1]):parts.append(y)
 s=norm(redact(', '.join(parts),d))
 if re.fullmatch(r'[a-z]{1,15}',s) or token(s) in {'dept','department','hospital','institute','address','laboratory','university','bjog','disclosures','acknowledgments','disclosure','affiliations','acknowledgements','faculty','authors','present','institution','abstract','editorial','support','grant'}:return ''
 return s
def pools(must=True):
 u,g,q,c=get(must);n=people()
 co={int(k):v for k,v in json.load((V/'transient.json').open()).items()} if (V/'transient.json').exists()else {}
 if must:assert len(co)>200
 d=pindex({a:n[a]for a in u.a},co)
 z=collections.defaultdict(dict);counts=Counter()
 g['safe']=[cleanse(t.raw,d[t.a])for t in g.itertuples()]
 for t in g.itertuples():
  s=t.safe
  k=(t.a,t.when);bits=token(s)
  if len(bits)<3:
   counts['empty_clean_rows']+=1;continue
  if matches(t.a,s,n):counts['focal_strings']+=1
  for p in check(s):counts['unsafe_'+p]+=1
  if redact(s,d[t.a])!=s:counts['court']+=1
  if not set(bits.split())<=set(token(t.raw).split()):counts['token_punct']+=1
  if bits not in z[k]:z[k][bits]=s
  elif len(s)<len(z[k][bits]):z[k][bits]=s
  counts['used_records']+=1
 for a,b in list(z):
  v=z[a,b];drop=[]
  # Omit duplicate subphrases only when the full words survive in the same order in one longer line.
  for k in v:
   if any(' '+k+' ' in ' '+s+' 'for s in v if k!=s):drop.append(k)
  for k in drop:v.pop(k)
  counts['subset_lines']+=len(drop)
  z[a,b]=sorted(v.values(),key=lambda s:(token(s),s))
  counts['shown_lines']+=len(v)
 print('counts',dict(counts),'sides',len(z),flush=True)
 for arr in [[len(t)for v in z.values()for t in v],[len(t) for t in z.values()],[sum(len(t) for t in v)for v in z.values()]]:
  print('min median p80 p90 p95 p99 max',np.round(np.quantile(arr,[0,.5,.8,.9,.95,.99,1]),2))
 if must:
  assert not any(k.startswith('unsafe_') or k in ['court','focal_strings']for k in counts)
 return u,g,q,z,counts
if __name__=='__main__':pools('--trial'not in sys.argv)
