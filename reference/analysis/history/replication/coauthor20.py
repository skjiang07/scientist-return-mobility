from timing20 import *
def networks():
 q=frame().merge(readp('person_index',['a','index0']),on='a')
 # Reconstruct former homelink joint publications by indexed identifiers across papers.
 db=dbprep();db.register('candidates',q[['index0','firstH','p0']])
 r=db.sql("""with prior as (
 select distinct j.index0,j.j,c.p0,j.reg=c.p0 as homelink
 from coauthors j join candidates c using(index0) join papers p using(index0,wid)
 where p.home and p.team<=50 and p.y between c.firstH-5 and c.firstH-1
 ), prev as (
 select index0,j,p0,bool_or(homelink) homelink from prior group by all
 ), each_paper as (
 select p.index0,p.wid,p.t,p.home,coalesce(bool_or(v.homelink),false) oldloc,
  coalesce(bool_or(v.homelink and v.p0=j.reg),false) stillhere,count(v.j)=0 free
 from papers p join candidates c using(index0) left join coauthors j using(index0,wid)
 left join prev v using(index0,j)
 where p.team<=50 and p.t between -4 and 5 group by all
 ), history as (
 select index0,count(*) filter(homelink) as oldn from prev group by index0
 )
 select index0,coalesce(max(h.oldn),0) as oldn,
 count(distinct t)filter(t in(-1,0)and free and home)=2 as clean,
 count(*)filter(t between -4 and -2)as prepubs,
 count(*)filter(t between 1 and 3)as newpubs,
 count(*)filter(t between 1 and 5)as newpubs5,
 count(*)filter(t between -4 and -2 and oldloc)>0 as prior3,
 count(*)filter(t between -1 and 0 and oldloc)>0 as during,
 count(*)filter(t between 1 and 3 and oldloc)>0 as post3,
 count(*)filter(t between 1 and 5 and oldloc)>0 as post5,
 count(*)filter(t between -4 and -2 and stillhere)>0 as prior_here,
 count(*)filter(t between 1 and 3 and stillhere)>0 as post_here,
 count(*)filter(t between 1 and 5 and stillhere)>0 as post_here5
 from each_paper left join history h using(index0) group by index0""").df()
 db.close()
 d=q.merge(r,on='index0',how='left')
 for c in ['oldn','prepubs','newpubs','newpubs5']:d[c]=d[c].fillna(0)
 for c in ['clean','prior3','during','post3','post5','prior_here','post_here','post_here5']:d[c]=d[c].eq(True)
 d['delta']=d.post3.astype(int)-d.prior3.astype(int)
 d['delta_here']=d.post_here.astype(int)-d.prior_here.astype(int)
 d['any_prior']=d.oldn>0
 d['pre_both']=d.prepubs.gt(0)&d.newpubs.gt(0)
 d['post_seen']=d.newpubs5.gt(0)
 d['prior_cat']=np.digitize(d.oldn,[1,3,6,12])
 d['team_cat']=np.digitize(d.newpubs5,[1,3,6,12])
 d.to_pickle(R/'coauthors_more.pkl')
 return d
def result(d,tag,needed,cols,rule='O',keys=KD):
 d=d.copy()
 d['route']=np.select([d[rule],d.S],['O','A'],default='D')
 d=d[d.route.isin(list(needed))]
 tab=d.groupby(keys+['route'],observed=True)[cols].mean().unstack().dropna()
 n=d.groupby(keys+['route'],observed=True).size().unstack().loc[tab.index]
 w=n.min(axis=1);country=n.index.get_level_values(0)
 out=[]
 for c in cols:
  for pair in ('OA','AD','OD'):
   a,b=pair
   if a in needed and b in needed:
    z=tab[c]*100
    est=z[a]-z[b];q=fit(est,w,country)
    extra=wild(est,w,country,seed=109386)if pair in ['OA','AD']and rule=='O' else {}
    out.append(dict(rule=rule,subset=tag,groups=needed,metric=c,pair=pair,eligible=len(d),n=int(n.sum().sum()),cells=len(n),weight=w.sum(),left=np.average(z[a],weights=w),right=np.average(z[b],weights=w),**q,**extra))
 return out
def calculate(d):
 a=d[d.B<=2009];b=d[(d.B<=2011)&(d.k>=5)];rows=[]
 y=['post5','post_here5','any_prior','post_seen']
 x=['prior3','during','post3','delta','prior_here','post_here','delta_here']
 subsets=[(a,'five','OAD',y,KD),(a[a.clean],'five_clean','OAD',y,KD),(a[a.any_prior],'five_at_risk','OAD',y[:2],KD),(a[a.any_prior&a.post_seen],'five_active','OAD',y[:2],KD),(a[a.any_prior&a.post_seen],'five_matched','OAD',y[:2],KD+['prior_cat','team_cat']),(b,'long_OA','OA',x,KD),(b,'long','OAD',x,KD),(b[b.clean],'long_clean','OAD',x,KD),(b[b.pre_both&b.any_prior],'long_active','OAD',x,KD),(b[b.pre_both&b.any_prior&~b.prior3&~b.during],'long_restart','OAD',['post3','post_here'],KD)]
 for sub,s,gr,cols,keys in subsets:
  for rule in ('OGP'if s in ['five','long','long_active']else'O'):
   rows.extend(result(sub,s,gr,cols,rule,keys))
 z=pd.DataFrame(rows);table(z,'coauthor_paired')
 show=z.query("rule=='O' and pair in ['AD','OA'] and metric in ['post5','delta','post3','any_prior'] and subset!='long_OA'")
 print(show[['subset','metric','pair','n','left','right','mid','lower','upper']].round(2).to_string(index=False))
if __name__=='__main__':calculate(networks())
