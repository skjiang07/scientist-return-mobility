"""Private formatting input, containing only evidence and the opaque codes for the respective workbook."""
from coverage29 import *
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
pm.registerFont(TTFont('ar','/System/Library/Fonts/Supplemental/Arial.ttf'))
from functools import lru_cache
@lru_cache(maxsize=50000)
def width(s):
 return sum((pm.stringWidth(ch,'ar',11)if ord(ch)<0x2fff else 11.7)for ch in s)
def lines(s,w=225):
 cnt=1;pos=0
 for wd in s.split():
  x=width(wd)
  if pos+x>w and pos>0:pos=0;cnt+=1
  while x>w:
   cnt+=1;x-=w-7
  pos+=x+width(' ')
 return cnt
def nlines(s,w=225):
 return sum(lines(v,w)for v in s.splitlines()) if s else 0
def epoch(yr):return '%d–%02d'%(int(yr)//5*5,(int(yr)//5*5+4)%100)
def parts(v,dts):
 group='   ·   '.join(sorted({epoch(t)for t in dts}));p=[group]
 if not v:return group+'\n[0]  No usable text  无可用文字',[]
 full=[f'[{j}]  '+x for j,x in enumerate(v,1)]
 n=1;rem=[]
 for j,s in enumerate(full):
  w=lines(s)
  if n+w<=18 or (j==len(full)-1 and n+w<=20):
   n+=w;p.append(s)
  else:
   assert j>0
   rem=full[j:];break
 return '\n'.join(p),rem
def continuations(v):
 splits=[];cache=[];n=0
 for s in v:
  w=lines(s,320)
  if n+w>19:
   assert cache
   splits.append('\n'.join(cache));cache=[];n=0
  cache.append(s);n+=w
 if cache:splits.append('\n'.join(cache))
 return splits
def ht(b,c,w):
 z=max(nlines(b,w),nlines(c,w))
 p=max(68,math.ceil(16.7*z+14))
 assert p<=390, (z,p)
 return p
def choices():
 return dict(D=['1 同一 Same','2 关联 Related','3 不同 Separate','4 不足 Unclear'],
 E=['1 名称 Name','2 异写 Alias','3 上级 Parent','4 校区 Campus','5 异名 Distinct','6 沿革 History','7 不足 Limited'],
 H=['0 未见 None','1 前期 Early','2 后期 Late','3 两期 Both','4 不明 Unsure'],
 I=['0 未见 None','1 前期 Early','2 后期 Late','3 两期 Both','4 不明 Unsure'],
 J=['1 连续 Yes','2 中断 Break','3 未明 Unknown'])
declarations=[
 ['独立完成','I worked on my own and did not discuss the cases with anyone.','全程独立判读，没有与他人讨论具体案例。'],
 ['资料范围','I used only this form and its guide. I did not look anyone or any institution up.','只用本表和说明，未检索个人、论文、机构或外部资料。'],
 ['工具使用','I did not use AI, automated translation or automated classification.','未用 AI、自动翻译或自动分类工具处理案例。'],
 ['事先知情','I had seen a key, classifications, hypotheses or study results before finishing.','完成前接触过答案键、自动分类、研究假设或研究结果。'],
 ['既往接触','I had previously reviewed cases in this study or recognised a person.','曾经参与本研究的判读，或在本次材料中认出了个人。'],
 ['其他情况','I encountered a possible identifier, unexpected disclosure or technical issue.','遇到疑似身份信息、意外获知的信息或技术问题。']]
manifestchoices=['是 Yes','否 No','不确定 Unsure']
rolechoices=['科研人员 Researcher','学生 Student','专业人员 Professional','其他 Other','暂不说明 Undisclosed']
def digest(s):return hashlib.sha256(s.strip().replace('\r\n','\n').encode('utf-8')).hexdigest()
def make():
 u,g,q,z,counts=pools()
 o=coverage(g,q,z,counts);assert o['literal_original_labels']==o['literal_labels_remaining_in_display']
 assert o['markers_in_final_display']==o['assigned_units_no_remaining_line']==0
 records={}
 key=pd.read_csv(V/'mapping.csv')
 for v in key.itertuples():
  p,s=parts(z[v.a,'old'],[v.prevA,v.lastA]);t,b=parts(z[v.a,'L'],[v.L])
  records[v.a]=(p,t,continuations(s),continuations(b))
 checks={}
 for idx,letter in enumerate('JK',1):
  body=[];more=[];caseLookup={};answer_hashes={}
  s=key.sort_values('place'+str(idx))
  for j,row in enumerate(s.to_dict(orient='records'),4):
   code=row['code'+str(idx)];p,t,s,b=records[row['a']];m=len(more)+4
   k=max(len(s),len(b))
   for l in range(k):
    first=s[l]if l<len(s)else ''
    last=b[l]if l<len(b)else ''
    more.append(dict(code=code,left=first,right=last,ht=ht(first,last,320),back=j,seq='%s / %s'%(l+1,k)))
   def flag(txt,parts):
    if parts:txt+='\n↳  续见 More!A'+str(m)+('–A'+str(m+len(parts)-1)if len(parts)>1 else '')
    return txt
   B=flag(p,s);C=flag(t,b)
   body.append(dict(code=code,left=B,right=C,ht=ht(B,C,225),link=m if k else 0))
   caseLookup[row['case']]=[p,t,s,b]
   answer_hashes[code]=[digest(B),digest(C)]+[[digest(l['left']),digest(l['right'])]for l in more[m-4:]]
  assert len(body)==420
  packet=dict(letter=letter,rows=body,more=more,options=choices(),declarations=declarations,yn=manifestchoices,roles=rolechoices)
  jwrite(V/f'blind{letter}.json',packet)
  jwrite(V/f'hashes{letter}.json',dict(rows=answer_hashes,options=choices(),yn=manifestchoices,roles=rolechoices,attest=declarations))
  checks[letter]=caseLookup
  print(letter,len(body),'overflow',sum(bool(v['link'])for v in body),len(more),'max height',max(v['ht']for v in body),np.median([v['ht']for v in body]))
 assert checks['J']==checks['K']
 jwrite(AU/'layout_check.json',dict(len_review=len(body),n_continuations=len(more),overflow_cases=sum(bool(v['link'])for v in body),median_height=np.median([v['ht']for v in body]),max_height=max(v['ht']for v in body),identical_evidence=len(checks['J'])))
if __name__=='__main__':make()
