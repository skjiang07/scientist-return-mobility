"""Human review. Read-only input. Release only aggregate counts, results and audit summaries."""
from pathlib import Path
import pandas as pd, numpy as np,os,csv,json,hashlib,zipfile,xml.etree.ElementTree as ET,posixpath
R=Path(os.environ['INITIAL_AUDIT']); P=Path(os.environ['P'])
B=P/'initial_assessment'; K=P/'initial_key';K2=P/'short_key'
F=P/'analysis_archive';CA=P/'printed_addresses/readers'
T=R/'table';E=R/'audit'
T.mkdir(exist_ok=True);E.mkdir(exist_ok=True)
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(d,n):
 d.to_csv(T/(n+'.csv'),index=False,encoding='utf-8-sig',float_format='%.15g')
 return d
def rec(d,n):
 (E/(n+'.json')).write_text(json.dumps(d,indent=2,default=lambda v:v.item())+'\n')
def readbook(p):
 with zipfile.ZipFile(p)as z:
  assert not z.testzip()
  tree=lambda x:ET.fromstring(z.read(x))
  rel={k.get('Id'):k.get('Target')for k in tree('xl/_rels/workbook.xml.rels')}
  path={a.get('name'):posixpath.normpath(posixpath.join('xl',rel[next(v for k,v in a.items() if k.endswith('}id'))])).lstrip('/')for a in tree('xl/workbook.xml').findall('.//{*}sheet')}
  assert set(path)=={'How to code','Cases'}
  def string(t):return ''.join(a.text or ''for a in t.findall('.//{*}t')) if t is not None else ''
  strings=[string(t)for t in tree('xl/sharedStrings.xml')]if 'xl/sharedStrings.xml'in z.namelist()else []
  def contents(n):
   sh=tree(path[n]);assert not sh.findall('.//{*}f')
   raw=[]
   for row in sh.findall('.//{*}row'):
    cells={}
    for l in row.findall('{*}c'):
     col=l.get('r').rstrip('0123456789')
     v=l.findtext('{*}v')
     txt=string(l.find('{*}is')) if l.get('t')=='inlineStr'else strings[int(v)] if l.get('t')=='s'else v or ''
     if txt:cells[col]=txt.strip()
    if cells:raw.append(cells)
   return raw
  dat=contents('Cases')
  hdr=dat.pop(0);assert hdr['A']=='Case'and hdr['H']=='Answer'
  assert len(dat)==140 and len({v['A']for v in dat})==140 and not any(v.get('I')for v in dat)
  return {int(v['A']):(tuple(v.get(c,'')for c in 'BCDEFG'),v.get('H',''))for v in dat},contents('How to code')
arms=('hub','other');labs=('same','different','not readable');readers=('reader1','reader2');cats=[(a,k)for a in arms for k in labs];cols=[a+'_'+k.replace(' ','_')for a,k in cats]
def original():
 d=pd.read_csv(K/'KEY.csv').set_index('case');assert len(d)==d.a.nunique()==d.index.nunique()==140
 assert h(K/'KEY.csv')==h(K/'KEY_do_not_open_before_coding_is_finished.csv')
 assert set(d.index)==set(range(101,241))
 pr=None
 for j,let in enumerate('AB'):
  desk,inst=readbook(B/f'Blind_check_coder_{let}_human.xlsx')
  orig,opts=readbook(B/f'Blind_check_coder_{let}.xlsx')
  assert set(d.index)==set(desk)==set(orig)
  assert inst==opts and all(desk[t][0]==orig[t][0] and not orig[t][1]for t in desk)
  if pr is not None:
   assert all(desk[t][0]==pr[t][0] for t in desk) and sum(i==j for i,j in zip(pr,desk))==1
  pr=desk
  s=pd.Series({k:v[1] for k,v in desk.items()})
  assert s.str.match(r'^[1234]( |$)').all()
  d['r'+let]=s.str[0].astype(int)
 assert (d[['rA','rB']]==4).sum().sum()==0
 s=pd.read_csv(K2/'KEY_short_do_not_open_before_coding_is_finished.csv').set_index('case_in_first_sheets')
 assert len(s)==70 and len(s.index.unique())==70
 assert (d.loc[s.index,['a','route','old_region']].values==s[['a','route','old_region']].values).all()
 d['short']=d.index.isin(s.index)
 d['grp']=np.where(d.route=='A',d.old_region,d.route)
 assert d.grp.value_counts().to_dict()==dict(hub=60,other=60,O=10,D=10)
 assert d[d.short].grp.value_counts().to_dict()==dict(hub=30,other=30,O=5,D=5)
 d['one']=d.rA.eq(3).astype(int);d['two']=d.rB.eq(3).astype(int)
 d['split']=(d.one+d.two)/2;d['both']=d.one*d.two;d['either']=np.maximum(d.one,d.two)
 d['same3']=d.one.eq(d.two);d['same4']=d.rA.eq(d.rB)
 rules=pd.read_csv(CA/'private_reader_outcomes.csv').set_index('a')
 assert rules.index.is_unique
 for c in readers:
  d[c]=d.a.map(rules[c]);assert d[d.route=='A'][c].isin(labs).all()
 st=pd.read_csv(F/'tables/address_strata.csv').set_index(['reader','orig'])
 other=pd.read_csv(CA/'address_strata.csv').set_index(['reader','orig'])
 assert st.index.is_unique and st.index.equals(other.index)
 np.testing.assert_allclose(st,other,rtol=0,atol=1.e-12)
 assert all(len(st.loc[c])==24 and abs(st.loc[c].mass.sum()-2700)<1.e-8 for c in readers)
 return d,st
def matrix(d):
 return np.bincount(4*(d.rA-1)+(d.rB-1),minlength=16).reshape(4,4)
def calc(x):
 x=np.asarray(x)
 n=x.sum((-2,-1));both=x[...,2,2];nn=x[...,:2,:2].sum((-2,-1))
 a=x[...,2,:].sum(-1);b=x[...,:,2].sum(-1)
 assert np.all(a+b-both+nn==n)
 pe=((n-a)*(n-b)+a*b)/n**2
 o=(both+nn)/n; f=x.trace(axis1=-2,axis2=-1)/n
 e4=(x.sum(-1)*x.sum(-2)).sum(-1)/n**2
 with np.errstate(divide='ignore',invalid='ignore'):
  return dict(agree3=o,agree4=f,ka3=(o-pe)/(1-pe),ka4=(f-e4)/(1-e4),pos=2*both/(a+b),neg=2*nn/(2*n-a-b),given_sep=(a+b)/(2*n))
def agree(d):
 m=matrix(d);a=calc(m)
 print('Full table',m.tolist(),a)
 if (E/'import_check.json').is_file():assert m.tolist()==json.loads((E/'import_check.json').read_text())['four']
 rng=np.random.default_rng(2712);tables=[];freq=[]
 for name,part in [('all',d),('A',d[d.route=='A']),('hub',d[d.grp=='hub']),('other',d[d.grp=='other']),('O',d[d.route=='O']),('D',d[d.route=='D']),('short70',d[d.short]),('rest70',d[~d.short])]:
  m=matrix(part);v=calc(m)
  row=dict(group=name,n=len(part),yes3=part.same3.sum(),yes4=part.same4.sum(),both_sep=part.both.sum(),one_only=(part.one*(1-part.two)).sum(),two_only=(part.two*(1-part.one)).sum(),both_same=(1-part.either).sum(),**v)
  for j in range(4):
   freq.append(dict(group=name,rater1=j+1,**{'rater2_'+str(k+1):int(m[j,k]) for k in range(4)}))
  if name in ('all','A','hub','other'):
   sim=sum(rng.multinomial(len(t),matrix(t).reshape(-1)/len(t),size=100000)for _,t in part.groupby('grp')).reshape(-1,4,4)
   for k,x in calc(sim).items():
    row[k+'_lo'],row[k+'_hi']=np.nanquantile(x,[.025,.975])
  tables.append(row)
 write(pd.DataFrame(freq),'cross_tabs')
 q=write(pd.DataFrame(tables),'agreement')
 print(q[['group','n','yes3','yes4','both_sep','both_same','one_only','two_only','agree3','ka3','agree3_lo','agree3_hi','ka3_lo','ka3_hi']].round(5).to_string(index=False))
 return q
def params(d,rd,v='split'):
 s=d[d.route=='A'].groupby(['old_region',rd])[v].agg(['size','sum']).reindex(pd.MultiIndex.from_tuples(cats),fill_value=0)
 return np.asarray(s['size'],int),np.asarray(s['sum'],float)
def base(d,st):
 z=d.query('route=="A"')
 result=[];checks=[];diagnostic=[]
 for rd in readers:
  w=st.loc[rd];n,v=params(d,rd)
  probs=np.divide(v,n,out=np.zeros(6),where=n>0)
  wt=w[cols].sum().values/w.mass.sum()*100
  for j,(group,k)in enumerate(cats):
   bt=z[(z.old_region==group)&(z[rd]==k)]
   result.append(dict(procedure=rd,origin=group,label=k,n=n[j],both_same=(1-bt.either).sum(),discordant=(1-bt.same3.astype(int)).sum(),both_separate=bt.both.sum(),same_weight=n[j]-v[j],separate_weight=v[j],rate=probs[j] if n[j]else np.nan,mass=wt[j],contribution=wt[j]*probs[j]))
  for k,t in [('all_A',z),('hub',z[z.old_region=='hub']),('other',z[z.old_region=='other'])]:
   auto=t[rd].eq('different')
   match=np.where(auto,t.split,1-t.split)
   readable=t[rd].ne('not readable')
   diagnostic.append(dict(procedure=rd,group=k,n=len(t),unreadable=len(t)-readable.sum(),mismatch3=(1-match*readable).sum(),mismatch3_rate=1-(match*readable).mean(),miss_separate=((1-auto)*t.split).sum(),call_separate=(auto*(1-t.split)).sum(),mismatch2=(1-match).sum(),mismatch2_rate=1-match.mean(),given_auto_sep=t.loc[auto,'split'].mean(),given_auto_same=t.loc[t[rd]=='same','split'].mean()))
  checks.append(dict(reader=rd,uncalibrated=(wt[1]-wt[4]),hub=wt[:3]@probs[:3],other=wt[3:]@probs[3:],difference=wt[:3]@probs[:3]-wt[3:]@probs[3:]))
 print(write(pd.DataFrame(result),'mapping').round(4).to_string(index=False))
 print(write(pd.DataFrame(diagnostic),'automated_discordance').round(4).to_string(index=False))
 print(write(pd.DataFrame(checks),'gap_check').round(4).to_string(index=False))
 write(st.reset_index(),'country_weights')
def sim_plan(d,st,reps=20000,seed=1):
 # Independent reproduction of the archived stream. Mimic its interleaving of beta and cluster draws.
 out=[];rng=np.random.default_rng(seed)
 for rd in readers:
  n,t=params(d,rd);p=t/np.where(n,n,1)
  w=st.loc[rd];mat=w[cols].to_numpy()*np.array([1,1,1,-1,-1,-1])
  mass=w.mass.to_numpy();g=len(w)
  def one():
   z=np.array([rng.beta(a+.5,b-a+.5)for a,b in zip(t,n)])
   sel=rng.integers(0,g,g)
   return (mat[sel].sum(axis=0)@z)*100/mass[sel].sum()
  vals=np.fromiter((one() for i in range(reps)),float,reps)
  lo,hi=np.quantile(vals,[.025,.975])
  val=mat.sum(0)@p*100/mass.sum()
  out.append(dict(procedure=rd,estimate=val,lo=lo,hi=hi,draws=reps,countries=g))
 return pd.DataFrame(out)
if __name__=='__main__':
 d,st=original();q=agree(d);base(d,st);res=write(sim_plan(d,st),'planned')
 challenge=(q.iloc[0].agree3<.80 or (res.lo<=0).any())
 print(res.to_string(index=False),'expand',challenge)
 print('controls expected',1-d.loc[d.grp=='O','split'].mean(),d.loc[d.grp=='D','split'].mean())
 assert not challenge
 np.testing.assert_allclose(res[['estimate','lo','hi']],[[10.081232,7.149699,13.312091],[10.838858,7.997681,14.385780]],rtol=0,atol=.00000051)
