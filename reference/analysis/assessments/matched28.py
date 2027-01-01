"""Test conditional rematching after removing multiple affiliations. Only aggregate exports."""
from stats24 import *
import os
ROOT=Path(os.environ['R'])
def save28(rows,name):
 d=pd.DataFrame(rows)
 assert set(d.columns).isdisjoint('a wid case id email raw inst route_key subject paper_id name key score_id'.split())
 d.to_csv(ROOT/'table'/(name+'.csv'),index=False,float_format='%.12g')
 return d
def run():
 study=Study('main');d=study.d;x=study.affil
 nold=d.a.map(x[x.old].groupby('a').i.nunique()); nnew=d.a.map(x[x.new].groupby('a').i.nunique())
 assert nold.notna().all() and nnew.notna().all()
 one=(nold==1)&(nnew==1); bun=(nold==2)&(nnew==1)
 whole=np.ones(len(d),bool)
 assert one.sum()==6691 and bun.sum()==1196 and int(d.identifier.sum())==4060
 assert (d.identifier<=d.group).all() and (d.group<=d.linked).all()
 printlog('O, O lacking observed personal link, O lacking any previous link',d.identifier.sum(),(d.identifier&~d.personal).sum(),(d.identifier&~d.linked).sum())
 # On every pair, an old ID entails a link to at least one old organisation.
 events=0;unlinked=0
 for k,g in d.groupby(scheme['F']):
  p=study.pair(g.index.values,'identifier')
  events+=p[0].sum();unlinked+=np.sum(p[0]&(p[1]==0))
 assert unlinked==0
 save28([dict(risk_set='all_F',observed_O=d.identifier.sum(),no_prior_personal=(d.identifier&~d.personal).sum(),no_prior_any=(d.identifier&~d.linked).sum(),possible_O=events,no_prior_pair=unlinked)],'link_exclusion')
 from review27 import original
 hu=original()[0];sel=hu[hu.route.eq('A')].set_index('a')
 d['audit_score']=d.a.map(sel.split)
 assert d.audit_score.notna().sum()==120
 usable=(~d.linked)&(~d.identifier)&(d.papers>0)
 nears=np.zeros(len(d),bool)
 for _,ix in d.groupby(scheme['F']).indices.items():nears[ix]|=study.near(ix,50).diagonal()
 rows=[];reviews=[]
 def rate(what,mask):
  local=d.S.eq(1)&~d.identifier
  z=d.loc[local&mask]
  for arm,t in [('both',z),('hub',z[z.h0==1]),('other',z[z.h0==0])]:
   s=t.audit_score.dropna()
   reviews.append(dict(scope=what,arm=arm,A_total=len(t),rated=len(s),both_separate=(s==1).sum(),split=s.eq(.5).sum(),both_same=s.eq(0).sum(),sum_score=s.sum()))
 rate('all',whole)
 settings=[('full',whole,'F',True,0),('one-one',one,'F',True,0),('omit-two-one',~bun,'F',True,0),('one-one-repeat',one&d.confirmed_twice,'F',True,0),('full_supply',whole,'Fb',True,0),('one-one_supply',one,'Fb',True,0),('full_50',whole,'F',True,50),('one-one_50',one,'F',True,50),('full_nofit',whole,'F',False,0),('one-one_nofit',one,'F',False,0)]
 for label,mask,mode,prof,near in settings:
  keep=usable&mask
  if near:keep&=~nears
  obs=[];exp=[];cluster=[];flips=[];pool=[];blocks=0;mx=0
  for key,g in d[keep].groupby(scheme[mode],sort=True):
   if len(g)<2:continue
   ix=g.index.values;pair=study.pair(ix,'identifier',nearest=near)
   local=pair[4];allowed=study.allowed(pair,'bar',prof)
   assert allowed.diagonal().all() and np.array_equal(g.S.to_numpy(),local.diagonal())
   ans=solve(allowed,local,fingerprint(9034,key,'identifier'),45000)
   obs.extend(local.diagonal());exp.extend((ans['p']*local).sum(1));cluster.extend(g.orig);flips.extend(ans['flips'])
   pool.extend(ix);blocks+=1;mx=max(mx,len(g))
  obs,exp=np.array(obs),np.array(exp);flips=np.asarray(flips,bool)
  stat=pub.Stat(cluster,100*(obs-exp),np.ones(len(exp)))
  lo,hi=stat.ci()
  rows.append(dict(subset=label,n=len(obs),countries=stat.G,blocks=blocks,maximum=mx,flips=sum(flips),events=obs.sum(),observed=100*obs.mean(),expected=100*exp.mean(),value=stat.theta,lo=lo,hi=hi,p=stat.p(),effect_changers=100*np.mean((obs-exp)[flips]),num_changing_origins=len(np.unique(np.asarray(cluster)[flips]))))
  printlog(label,len(obs),sum(flips),round(stat.theta,5),round(lo,4),round(hi,4))
  if label=='full':assert abs(stat.theta-6.21426808402)<1.e-7 and sum(flips)==1628
  if label=='full_supply':assert abs(stat.theta-1.99)<.005 and sum(flips)==651
  if label=='one-one' or label=='full' or label=='full_supply':
   rate(label,d.index.isin(pool))
   rate(label+'_variable',d.index.isin(np.array(pool)[flips]))
  save28(rows,'specialty')
  save28(reviews,'address_under_matching')
if __name__=='__main__':run()
