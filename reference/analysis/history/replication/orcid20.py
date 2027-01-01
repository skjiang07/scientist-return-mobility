"""Instrument the existing deterministic path selector without altering it or retaining an ORCID identifier."""
from timing20 import *
import itertools
def paths():
 source=(H/'analysis/orcid.py').read_text()
 source=source.split('entries = pd.read_parquet')[0].replace('from common import *','')
 instr='''return dict(before_c=before.client,away_c=abroad.client,back_c=back.client,role0=before.role,rolea=abroad.role,role1=back.role,m0=before.mode,m1=back.mode,months0=bool(before.v and abroad.u),months1=bool(abroad.v and back.u),duration0=end(before)-start(before)+1,duration1=end(back)-start(back)+1,durationA=end(abroad)-start(abroad)+1,host=abroad.cc,kind=kind,'''
 assert source.count('return dict(kind=kind,')==1
 ns={};exec(compile(source.replace('return dict(kind=kind,',instr),'orcid_in_memory','exec'),ns)
 entries=readp('job_histories')
 ok=entries.person.is_monotonic_increasing
 assert ok
 jobs=entries[entries.role.isin(ns['JOBS'])]
 Entry=ns['Entry'];path=ns['path']
 g0=itertools.groupby(entries.itertuples(index=False,name=None),key=lambda v:v[0])
 work=(path([Entry(*i[1:]) for i in g])for _,g in g0)
 t=pd.DataFrame([i for i in work if i is not None])
 e=readp('institutions');PIDs=loc(e)
 for j in '01':
  for c in ('i','cc','kind','rprimary','family','lon','lat'):
   t[c+j]=e[c].values[t['j'+j]]
 t=t[(t.kind=='job')&(t.kind0=='education')&(t.kind1=='education')].reset_index(drop=True)
 assert len(t)==1547 and (t.orig==t.cc0).all()and (t.orig==t.cc1).all()and t.rprimary0.min()>0 and t.rprimary1.min()>0
 t['a']=np.arange(len(t));t['late']=(t.k>=6).astype(int);t['p0']=t.rprimary0;t['p1']=t.rprimary1;t['S']=t.p0==t.p1
 for x,j in zip('ft','01'):
  t[x]=t['i'+j].map(lambda k:frozenset([k]))
  t[x+'g']=t['family'+j].map(lambda k:frozenset([k]))
  t[x+'s']=t['i'+j].map(lambda k:frozenset([PIDs[k]]))
 t['O']=t.i0==t.i1;t['G']=t.family0==t.family1;t['P']=t.G|(t.i0.map(PIDs)==t.i1.map(PIDs))
 t['paper_site']=t.G|((abs(t.lon0-t.lon1)<1e-5)&(abs(t.lat0-t.lat1)<1e-5))
 t['any_c']=t.before_c|t.away_c|t.back_c;t['home_c']=t.before_c|t.back_c
 t['idmatch']=(t.m0=='id')&(t.m1=='id')
 t['roleknown']=(t.role0!='missing')&(t.role1!='missing')&(t.rolea!='missing')
 t['homeprof']=t.role0.isin(['faculty','postdoctoral'])&t.role1.isin(['faculty','postdoctoral'])
 t['fullydated']=t.months0&t.months1
 t['long']=(t[['duration0','duration1','durationA']].min(axis=1)>=12)
 t['inuse']=t.groupby(['orig','period']).late.transform('nunique')==2
 assert t.inuse.sum()==1463
 counts=dict(all_jobs=int(len(jobs)),client=int(jobs.client.sum()),path_records=len(t),id_education=int(t.idmatch.sum()),different_site=int((t.P!=t.paper_site).sum()))
 for lbl,x in [('all',t),('used',t[t.inuse])]:
  counts[lbl]={c:int(x[c].sum()) for c in ['any_c','before_c','away_c','back_c','home_c','idmatch','roleknown','homeprof','fullydated','long','inuse','O','G','P','late']}
 print(counts,flush=True)
 js(Z/'ORCID_provenance.json',counts)
 t.to_pickle(R/'orcid_more.pkl')
 return t
def raw(t,r='O'):
 p=t.groupby(['orig','period','late'])[r].agg(['size','mean']).unstack().dropna()
 if len(p)<2:return {}
 w=p['size'].min(axis=1)
 d=100*(p['mean'][1].astype(float)-p['mean'][0].astype(float))
 g=p.index.get_level_values(0)
 a=fit(d.values,w,g);early=100*np.average(p['mean'][0],weights=w)
 return dict(n=p['size'].sum().sum(),early=early,later=early+a['est'],**a,**wild(d,w,g))
def run(t):
 rows=[];keys=['orig','period']
 for lab,sel in [('all',t),('no_client',t[~t.any_c]),('identifiers',t[t.idmatch]),('known_roles',t[t.roleknown]),('academic_home_jobs',t[t.homeprof]),('dated_transitions',t[t.fullydated]),('year_duration',t[t.long]),('k4plus',t[t.k>=4]),('continuous_quality',t[t.idmatch&t.roleknown&t.long])]:
  if len(sel)<60:continue
  for r in ('OGP' if lab in ['all','identifiers']else 'O'):
   a=raw(sel,r)
   if not a:continue
   c=cond(sel,r,keys,nmc=16000)
   b=condstat(c);v=wild(c.ex,c.n,c.orig)
   out=dict(subset=lab,rule=r,N=len(sel),**{'raw_'+k:y for k,y in a.items()},**{'C1_'+k:y for k,y in {**b,**v}.items()})
   try:
    e=temporal(sel,r,keys,nmc=16000)
    row=tstat(e)
    stats2=wild(e.change,e.w,e.orig)
    out.update({'C2_'+k:y for k,y in {**row,**stats2}.items()})
   except (ValueError,KeyError,IndexError,ZeroDivisionError) as err:print(lab,r,str(err))
   print(lab,r,int(a['n']),round(a['est'],2),int(b['n']),np.round([v['mid'],v['lower'],v['upper'],out.get('C2_est',np.nan)],2),flush=True)
   rows.append(out);table(pd.DataFrame(rows),'ORCID_sensitivity')
if __name__=='__main__':run(paths())
