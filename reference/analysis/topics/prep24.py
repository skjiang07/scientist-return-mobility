from env24 import *
from number_of_institutions import Table
import duckdb
def prep():
 d=read('movers')
 assert len(d)==133860 and int((d.B<=2014).sum())==83957 and d.a.nunique()==len(d)
 v=pub.returns(d)
 assert len(v.query("B<=2014"))==18666
 entities=read('institutions')
 rem=read('person_index')
 if os.environ.get('W') and (Path(os.environ['W'])/'lab/private/base.pq').exists():
  old=Path(os.environ['W'])/'lab'/'private'
  b=pd.read_parquet(old/'base.pq',columns=['a','firstH','index0','lastA','B','p0','h0','orig'])
  z=b.merge(d,on='a',validate='one_to_one',suffixes=('_old',''))
  z=z.merge(rem[['a','index0']],on='a',suffixes=('_1',''))
  log={c:int((z[c+'_old']!=z[c]).sum()) for c in ['lastA','B','p0','h0','orig','firstH']};log.update(index_neq=int((z.index0!=z.index0_1).sum()),n=len(z))
  e0=pd.read_parquet(old/'entities.pq',columns=['i','family','rprimary'])
  ez=entities.merge(e0,on='i',validate='one_to_one',suffixes=('','_old'))
  log.update(entities=len(ez),same_order=np.array_equal(e0.i,entities.i),rneq=int((ez.rprimary!=ez.rprimary_old).sum()),family_neq=int((ez.family!=ez.family_old).sum()),same_groups=bool(ez.groupby('family').family_old.nunique().max()==1 and ez.groupby('family_old').family.nunique().max()==1))
  printlog('earlier roster and taxonomy',log)
  tojson('crosswalk',log)
 inst=read('institution_years',['a','y','i'])
 before=read('links_before').merge(entities[['i','family']],on='i',validate='many_to_one')
 before=before[['a','family','own']].drop_duplicates();before.to_parquet(private('known'),index=False)
 sup=Table()
 out=[]
 for pool in ['main','second']:
  a=pub.sample(v,pool)
  a=a.merge(rem[['index0','a']],on='a',validate='one_to_one')
  a['S']=(a.p0==a.p1).astype(int);a['late']=(a.k>=6).astype(int)
  assert len(a)==[10595,2555][pool=='second']
  x=pub.institutions(a)
  for rule in rules:
   a[rule]=pub.Links(a,x,rule).O
   assert ((a[rule]&~a.S.astype(bool)).sum()==0)
  new=x.query('new')[['a','family']].drop_duplicates()
  got=new.merge(before,on=['a','family'])
  for name,mask in [('linked',got.a.notna()),('personal',got.own),('coauthor',~got.own)]:
   a[name]=a.a.isin(got[mask].a)
  assert (a.group<=a.linked).all()
  yy=inst.merge(a[['a','L']],on='a')
  a['confirmed_twice']=a.a.isin(yy[yy.y==yy.L].merge(yy.assign(y=yy.y+1),on=['a','i','y']).a)
  num,sz=sup.others(a,x)
  for r in rules:a['number_'+r]=num[r];a['size_'+r]=sz[r]
  for c in ['number','size']:
   a[c]=a[c+'_identifier']
   a[c+'_half']=(a[c]>a.groupby(['orig','period','h0'])[c].transform('median')).astype(int)
   a[c+'_band']=np.floor(np.log2(1+a[c])).astype(int)
  a['lband']=np.maximum(0,(a.L-2000)//5)
  a['agebin']=np.digitize(a.age,[5,10])
  a.to_parquet(private('people_'+pool),index=False);x.to_parquet(private('inst_'+pool),index=False)
  for rule in rules:
   nope=a[~a[rule]]
   for what,t in [('all',a),('outside',nope),('outside_nolink',nope[~nope.linked])]:
    use=t.groupby(['orig','period','field']).a.transform('size')>=2
    out.append(dict(pool=pool,rule=rule,sub=what,n=len(t),O=t[rule].sum(),A=(t.S-t[rule]).sum(),D=(1-t.S).sum(),comparable_in_field=use.sum(),at_least_two_origins=(t.groupby(["orig","period","field"]).p0.transform("nunique")>=2).sum(),linked=t.linked.sum()))
  printlog(pool,'known and unlinked',sum(~a.linked),'S',a.S.sum(),'O',a.identifier.sum())
 t=csvout(out,'cohort')
 u=t.query("pool=='main' and rule=='identifier'")
 assert list(u.comparable_in_field)[1:]==[6255,5048] and u.iloc[-1].at_least_two_origins==4921 and u.iloc[0].O==4060 and u.iloc[0].A==1798
 printlog('ready')
if __name__=='__main__':prep()
