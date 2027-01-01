"""Validation independent of the fast rolling topic/region code.
The SQL audit recomputes matches from distinct authors and calendar years.
It includes both realized and exchanged destinations and cross-checks local
counts. Seed checks vary assignment paths, not the uncertainty interval.
"""
from stats24 import *
import duckdb
def test_sql():
 a=Study('main');d=a.d
 d=d.reset_index(drop=True)
 x=a.affil;m=score_file('main','main')
 own=x[x.old].groupby('a').family.agg(set)
 known=pd.read_parquet(private('known')).groupby('a').family.agg(set)
 db=duckdb.connect()
 db.execute("set threads=5;set memory_limit='5GB'")
 db.execute(f"set temp_directory='{WORK}/verify_tmp'")
 idx=d[['index0','firstH','L','a0']].copy()
 db.register('persons',idx)
 db.execute(f"""create temp table focal_set as select index0, yr, wid, topic, firstH,L,a0, min(cid) c1,max(cid) c2
 from read_parquet('{WORK}/focal/*.pq')join persons using(index0) where topic>0 group by all""")
 ent=read('institutions',['family','rprimary']).reset_index().rename(columns={'index':'j'})
 db.register('ent',ent)
 db.execute(f"""create view allincs as select distinct_table.a, year, topic, rprimary, family from
   (select a,j,y+1991 as year,topic from read_parquet(['{WORK}/external/*.pq','{WORK}/later/external/*.pq'])) distinct_table join ent using(j)""")
 look=x[x.new].groupby('a').family.agg(set)
 gen=np.random.default_rng(20262412)
 regs=d.p0.to_numpy();rr=m['ii'];cc=m['jj'];show=[]
 for y in [1999,2005,2012,2017,2022]:
  conditions=[]
  if y<=2012:conditions+=['main']
  if y>=2005:conditions+=['supply_now','both_now','abroad_now']
  tt={}
  needed=set()
  for k in conditions:
   target=(d.firstH if k=='main'else d.L-1).values[rr]==y
   if not target.any():continue
   first=gen.permutation(np.flatnonzero(target&(rr==cc)))[:175]
   second=gen.permutation(np.flatnonzero(target&(rr!=cc)))[:225]
   ii=np.r_[first,second];jj=np.unique(rr[ii])
   persons=d.iloc[jj][['index0']].copy();db.register('want',persons)
   pred='yr between firstH-5 and firstH-1'if k in ('main','supply_now')else'yr between L-6 and L-2'
   if k=='abroad_now':pred+=' and c1=c2 and c1>0 and c1!=a0 and yr>=firstH'
   tab=db.sql(f"""select index0,topic,count(distinct wid) as n from focal_set semi join want using(index0)
      where {pred} group by all""").df()
   tt[k]=(ii,tab);needed.update(tab.topic)
  if not needed:continue
  t=pd.DataFrame(dict(topic=list(needed)));db.register('req',t)
  r=db.sql(f"""select family,topic,rprimary from allincs semi join req using(topic)
   where year between {y-5} and {y-1} group by all
   having count(distinct a)>=3 and count(distinct year)>=2""").df()
  ft=r.groupby('topic').family.agg(set).to_dict()
  fr=r.groupby(['topic','rprimary']).family.agg(set).to_dict()
  for mode,(ii,tab)in tt.items():
   w=score_file('main',mode)
   assert (w['ii']==rr).all()and(w['jj']==cc).all()
   dic={k:dict(zip(u.topic,u.n))for k,u in tab.groupby('index0')}
   gaps=[];nd=[];valid=obs=0
   for ix in ii:
    i=rr[ix];j=cc[ix];n=d.index0[i];id_i=d.a[i];id_j=d.a[j]
    q=dic.get(n,{})
    den=sum(q.values())
    assert den==w['papers'][i],(mode,y,den,w['papers'][i])
    ok=sum(ww for tau,ww in q.items() if ft.get(tau,set())&look[id_j])
    est=ok/den if den else 0.
    gaps.append(abs(est-float(w['score'][ix])));obs+=int(i==j);valid+=int(den>0)
    if mode=='main':
     for aset,e in [(own[id_i],d.n_local[i]),(known[id_i],d.n_unlinked[i])]:
      val=sum(ww*len(fr.get((tau,regs[i]),set())-aset)for tau,ww in q.items())/den
      nd.append(abs(val-e))
   assert max(gaps)<2e-6 and max(nd or [0])<1e-7,(mode,y,max(gaps),max(nd or [0]))
   show.append(dict(model=mode,year_exclusive=y,candidates=len(ii),observed=obs,nonmissing=valid,alternative=len(ii)-obs,max_abs_score_error=max(gaps),supply_tests=len(nd),max_abs_supply_error=max(nd)if nd else None))
  csvout(show,'sql_checks');printlog('SQL',y,sum(r['candidates']for r in show))
def mc_stability():
 a=Study('main');d=a.d;rows=[]
 for tag in ['joint','hub_joint','unlinked','hub_initial','joint_exact','status_joint','hub_joint_Fh']:
  pri=optget(tag)
  pars=(set_c1()|set_hub())[tag]
  scope=tag.startswith('hub')
  for name,tag2 in [('first',tag),('final',tag+'_hi'),('new_starts',tag+'_again')]:
   if name=='new_starts':
    if tag not in ['joint','hub_joint','joint_exact']:continue
    z=a.outcome(tag2,**pars,sweeps=60000,seed=290451)
   else:z=get(tag2)
   assert np.array_equal(z.keep,pri.keep)and np.array_equal(z.switch,pri.switch)
   if scope:
    b=balance(d,keys=K if tag.endswith('Fh')else KD)
    sz=b.weight*(2*b.h0.astype(float)-1);den=b.weight@b.h0
    def val(x):return 100*(sz@x.loc[b.index])/den
   else:
    def val(x):return 100*x[z.keep].mean()
   err=val(z.exp-pri.exp)
   path=WORK/'solutions'/('main_'+tag2+'.checks')
   v=json.loads(path.read_text())
   printlog('repeat',tag,name,round(val(z['diff']),5),'error',round(err,5))
   rows.append(dict(tag=tag,stage=name,x=val(z['diff']),minus_long=-err,chain_gap=val(z.chain),mean_absolute_error=100*(z.exp-pri.exp)[z.keep].abs().mean(),**{k:v[k]for k in ['mcsize','mcnum','steps','sweeps','seed','reject']}))
   assert abs(err)<.1
  csvout(rows,'repeatability')
if __name__=='__main__':
 for item in sys.argv[1:]:
  {'sql':test_sql,'repeat':mc_stability}[item]()
