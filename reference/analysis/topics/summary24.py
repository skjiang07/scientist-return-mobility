from stats24 import *
def daily(pool):
 s=Study(pool);d=s.d
 cases=(set_c1()|set_hub()) if pool=='main'else secondlist()
 c1=[];hub=[];geo=[];subs=[];ctr=[];a=[];f=[];sc=[];mored=[];xx=[];hh=[]
 for name,opts in cases.items():
  q=optget(name,pool)
  if opts.get('scope')!='fig4':
   v=c1stat(d,q,extrainfo=True,verbose=name in ('joint','joint_exact','replicate','unlinked','status_joint','professional','joint_def_site','joint_supply_band'))
   c1.append(dict(pool=pool,tag=name,**v))
   if name in ['joint','joint_def_site','joint_exact','unlinked','status_joint','replicate','joint_supply_band','joint_return_band','joint_distance_50','joint_same_hub']:
    c=q.loc[q.keep].assign(country=d.orig).groupby('country').agg(people=('keep','size'),move=('switch','sum'),variable=('variable','sum'),observed=('obs','sum'),expected=('exp','sum'),diff=('diff','sum'))
    c['pp']=100*c['diff']/c.people
    for country,row in c.iterrows():geo.append(dict(pool=pool,tag=name,country=country,**row.to_dict()))
    for by in ['dom','period','field']:
     if by=='field'and name!='joint':continue
     for v,ii in d.groupby(by).indices.items():
      b=(d[by]==v)&q.keep
      if b.sum()<20:continue
      vals=c1stat(d,q,b)
      subs.append(dict(pool=pool,tag=name,by=by,level=v,**vals))
   if name in ['joint','unlinked','status_joint','joint_exact']:
    for key,mask in [('all',d.S>=0),('coverage_zero',d.fit==0),('coverage_middle',d.fit.between(.000001,.999999)),('coverage_one',d.fit==1),('hub',d.h0==1),('nonhub',d.h0==0),('at_least_five',d.papers>=5),('fewer_than_five',d.papers<5),('linked',d.linked),('unlinked',~d.linked),('pre_visible',d.active==1),('pre_inactive',d.active==0),('early',d.late==0),('late',d.late==1)]:
     take=np.asarray(q.keep&mask)
     if take.sum()<1:continue
     r=c1stat(d,q,take);r['fraction_of_excess']=q.loc[take,'diff'].sum()/q.loc[q.keep,'diff'].sum()
     mored.append(dict(pool=pool,tag=name,which=key,**{k:v for k,v in r.items() if k not in ('min_local','max_local')}))
  else:
   # Ledger of exchange and weighting strata. Primary F and return-bin checks rebalance on their own cells.
   key=opts['scheme_id']
   bkey=K if key in ['F','Fh']else scheme['Ry']if key=='Ry'else KD
   special=name in ['hub_initial','hub_professional','hub_status','hub_joint','hub_joint_F','hub_joint_Dh','hub_joint_Fh','hub_joint_group','hub_joint_site','hub_exact']
   v,c,rx=hubstat(d,q,bkey,plus=special)
   hub.append(dict(pool=pool,tag=name,scheme=key,**v))
   book=c.copy()
   book['gap']=100*(book.ho-book.no-book.he+book['ne'])/book.mass
   book['raw']=100*(book.ho-book.no)/book.mass
   book['r']=(book.ho*book['ne'])/(book.he*book.no).replace(0,np.nan)
   for country,row in book.iterrows():hh.append(dict(pool=pool,tag=name,country=country,**row.to_dict()))
   if special:
    for by in ['dom','period']:
     for v1,idx in d.groupby(by).indices.items():
      vals,ct,rs=hubstat(d,q,bkey,np.array(d[by]==v1))
      sc.append(dict(pool=pool,tag=name,by=by,level=v1,**vals))
   if name in ['hub_initial','hub_professional','hub_status','hub_joint','hub_joint_F','hub_joint_Dh','hub_joint_Fh','hub_joint_group','hub_joint_site','hub_exact','hub_joint_site_Fh','hub_joint_group_Fh','hub_joint_year']:
    init=optget('hub_initial'+('_group'if '_group'in name else '_site' if '_site'in name else ''),pool)
    for ident,m in [('common_215',None),('outside_O',q.free),('switchable',q.switch),('variable_total',q.variable),('active_and_3',((d.papers>=3)&(d.active>0)))]:
     try:
      b2,_,_=hubstat(d,q,KD,inside=m)
      dt=hubdiff(d,q,init,KD,inside=m)
     except (ZeroDivisionError,AssertionError,ValueError) as err:
      raise ValueError((name,ident))from err
     f.append(dict(pool=pool,tag=name,which=ident,**b2,**pref(dt,'delta_')))
   if name in ['hub_initial','hub_joint','hub_joint_group','hub_joint_site','hub_joint_Fh']:
    # Restrict to people who could change region in the JOINT model only.
    cmp=optget('hub_joint',pool);b2,_,_=hubstat(d,q,KD,inside=cmp.switch)
    f.append(dict(pool=pool,tag=name,which='common_ID_joint_switch',**b2))
 for ta,tb in [('joint','unlinked'),('status_joint','replicate'),('status_joint','status'),('professional','replicate'),('joint_exact','joint'),('status','replicate'),('status_joint','professional'),('joint_supply_band','noties_supply_bands'),('joint_supply_med_two','noties_supply_median'),('unlinked','unlinked_free')]:
  if ta not in cases or tb not in cases:continue
  z1,z2=optget(ta,pool),optget(tb,pool)
  assert (z1.keep==z2.keep).all()
  ctr.append(dict(pool=pool,test='c1',first=ta,second=tb,**c1diff(d,z1,z2)))
 for ta,tb in [('hub_joint','hub_initial'),('hub_joint','hub_professional'),('hub_joint','hub_status'),('hub_status','hub_initial'),('hub_professional','hub_initial'),('hub_joint_group','hub_initial_group'),('hub_joint_site','hub_initial_site'),('hub_joint_F','hub_initial_F'),('hub_joint_Fh','hub_initial_Fh'),('hub_joint_Fh','hub_joint')]:
  if ta not in cases or tb not in cases:continue
  z1,z2=optget(ta,pool),optget(tb,pool)
  ctr.append(dict(pool=pool,test='fig4',first=ta,second=tb,n=len(balance(d)),**hubdiff(d,z1,z2)))
 for tag,z in [('C1',optget('replicate',pool)),('no_link',optget('unlinked',pool)),('primary',optget('joint',pool)),('same_status',optget('status_joint',pool))]:
  m=z.keep;u=d[m]
  a.append(dict(pool=pool,stage=tag,n=len(u),median_papers=u.papers.median(),pct_typed=100*u.papers.sum()/u.allpapers.sum(),median_topics=u.ntop.median(),
                pct_threeplus=100*(u.papers>=3).mean(),mean_fit=u.fit.mean(),fit0=100*(u.fit==0).mean(),fit1=100*(u.fit==1).mean(),pct_no_active=100*(u.active==0).mean(),pct_age40=100*(u.age>40).mean(),
                prior_observed=100*u.linked.mean(),prior_expected=100*z.explt[m].mean(),pct_ned=100*(u.n_unlinked==0).mean(),**pref(stat(u.orig,100*(u.fit-z.expfit[m]),np.ones(len(u))),'fit_excess_')))
 for name,l in [('c1',c1),('countries',geo),('hub',hub),('hub_countries',hh),('bygroup',subs),('contrasts',ctr),('profiles',a),('hub_support',f),('hub_bygroup',sc),('conditioning',mored)]:
  csvout(l,pool+'_'+name)
 printlog('summarized',pool,len(c1),len(hub))
if __name__=='__main__':
 for p in sys.argv[1:] or ('main','second'):daily(p)
