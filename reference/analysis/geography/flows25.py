from base25 import *
def counts(d):
 n=len(d);q=d[d.D];p=q[q.h0.eq(0)];t=q[q.h0.eq(1)]
 n0=d.h0.eq(0).sum();n1=n-n0
 uu=len(p)-p.h1.sum();uh=int(p.h1.sum());hh=int(t.h1.sum());hu=len(t)-hh
 assert uh-hu==d.G.sum()
 def pct(x,y):return x*100/y if y else np.nan
 return dict(n=n,U=n0,H=n1,local_U=n0-len(p),local_H=n1-len(t),D=len(q),D_U=len(p),D_H=len(t),UU=uu,UH=uh,HU=hu,HH=hh,net=uh-hu,
  Uh_pct=pct(uh,len(p)),Hh_pct=pct(hh,len(t)),Hu_pct=pct(hu,len(t)),Dh_pct=pct(hh+uh,len(q)),
  U_D_pct=pct(len(p),n0),H_D_pct=pct(len(t),n1),U_cross=pct(uh,n0),H_cross=pct(hu,n1),
  before=100*d.h0.mean(),after=100*d.h1.mean(),G=100*d.G.mean(),D_net=100*q.G.mean(),opportunity_U=100*p.chance.mean(),opportunity_H=100*t.chance.mean(),
  G0=100*(d.stock_hub-d.h0).mean(),GD0=100*(d.h1-d.stock_hub).mean(),
  D_cond=100*q.delta.mean(),cond_U=100*p.delta.mean(),cond_H=100*t.delta.mean(),
  equilibrium=pct(uh/n0,uh/n0+hu/n1) if n0*n1 else np.nan, crossing_fraction=pct(uh-hu,uh+hu))
def inference(d,pool,full=True):
 sub=d[d.D];p=sub[sub.h0.eq(0)];q=sub[sub.h0.eq(1)]
 w=[]
 def m(stat,k,values,wg=None):
  w.append(dict(pool=pool,metric=stat,n=len(k),**avg(k.orig,values,wg)))
 m('G',d,d.G);m('D_net',sub,sub.G);m('U_to_H_given_D',p,p.h1);m('H_to_U_given_D',q,1-q.h1);m('U_more_half',p,p.h1-.5);m('U_prior_gap',p,p.delta);m('H_prior_gap',q,q.delta);m('D_prior_gap',sub,sub.delta)
 m('U_to_H_given_U',d[d.h0==0],d.loc[d.h0==0,'h1']);m('H_to_U_given_H',d[d.h0==1],1-d.loc[d.h0==1,'h1'])
 m('diff_pre_stock',d,d.h1-d.stock_hub)
 if full:
  m('G_country_equal',d,d.G,1/d.groupby('orig').a.transform('size'))
  m('G_both_active',d[(d.size0*d.size1)>0],d.loc[(d.size0*d.size1)>0,'G'])
  m('G_bidirectional',sub[sub.G!=0],sub.loc[sub.G!=0,'G'])
  m('G_prior_excl_origin',d,np.where(d.D,d.delta,0))
  m('H_to_H_given_D',q,q.h1)
  m('before',d,d.h0);m('after',d,d.h1)
  m('G_at_D_50',d,d.G)
  w[-1].update(metric='G_iso',**summaries(pub.Stat(d.orig,100*d.G,np.ones(len(d))),alpha=.025))
  u=1-sub.h0; h=sub.h0
  w.append(dict(pool=pool,metric='U_vs_H_given_D',n=len(sub),**sdif(sub.orig,u*sub.h1,u,h*sub.h1,h)))
  u=1-d.h0; h=d.h0
  w.append(dict(pool=pool,metric='U_cross_vs_H_cross',n=len(d),**sdif(d.orig,u*d.h1,u,h*(1-d.h1),h)))
  w.append(dict(pool=pool,metric='U_D_vs_H_D',n=len(d),**sdif(d.orig,u*d.D,u,h*d.D,h)))
 return w
def balanced(d,phase='returns',keys=CEL):
 s=d.groupby(keys+['h0']).size().unstack('h0').dropna()
 smaller=s.min(axis=1)
 x=d.merge(smaller.rename('small').reset_index(),on=keys)
 x['wt']=x.small/x.groupby(keys+['h0']).a.transform('size')
 y=[]
 for col in ('national','missing','observed','S','O','A','D','D_to_H','D_to_U','different_side','all_to_H','all_to_U'):
  if col not in x:continue
  o=x[col].astype(float)*x.wt
  k=x.h0.astype(int)
  mass=x.wt*k
  gap=pub.Stat(x.orig,100*o*(2*k-1),mass)
  g=dict(denominator=phase,grouping='.'.join(keys),units=len(x),cells=len(s),n_U=(k==0).sum(),n_H=(k==1).sum(),total_wt=mass.sum(),measure=col,U=100*(o*(1-k)).sum()/mass.sum(),H=100*(o*k).sum()/mass.sum(),**summaries(gap))
  y.append(g)
 return y
def tracking(d,pool):
 b=read('movers').query(cohorts[pool]);b=b[b.p0>0]
 r=pd.read_parquet(private('returns')).query(cohorts[pool]);r=r[r.k.le(10 if pool=='main' else 5)]
 b=b.merge(d[['a','p1','h1','D','A','O','S']],on='a',how='left',validate='one_to_one')
 b['national']=b.a.isin(r.a)
 b['observed']=b.p1.notna()
 b['missing']=b.national & ~b.observed
 assert b.observed.sum()==len(d)
 for col in ['D','S','O','A']:b[col]=b[col].eq(True)
 b['all_to_H']=b.h1.eq(1);b['all_to_U']=b.h1.eq(0)
 b['D_to_H']=b.D&b.all_to_H;b['D_to_U']=b.D&b.all_to_U
 b['different_side']=b.observed&b.h0.ne(b.h1)
 return b
def main():
 cols=[];g=[];ww=[];std=[];decomp=[]
 for pool in ('main','second','five_years'):
  d=load(pool)
  for label,h in [('all',d),('early',d[d['k']<=5]),('late',d[d['k']>=6])]:
   if h.empty or label!='all'and pool!='main':continue
   cols.append(dict(pool=pool,slice=label,**counts(h)))
   ww+=inference(h,pool if label=='all' else label,label=='all')
  for x in ('orig','dom','period','late','field'):
   for j,p in d.groupby(x):
    if x=='field'and len(p)<30:continue
    a=dict(pool=pool,by=x,level=j,**counts(p))
    if x in ('dom','period') or (x=='late' and pool=='main'):
     for name,k,values in [('G',p,p.G),('Ud',p[(p.h0==0)&p.D],p.loc[(p.h0==0)&p.D,'h1']),('UX',p[(p.h0==0)&p.D],p.loc[(p.h0==0)&p.D,'delta'])]:
      a.update({name+'_'+k2:v for k2,v in avg(k.orig,values).items()})
    g.append(a)
  b=tracking(d,pool)
  for stage,t in [('departures',b),('all_returns',b[b.national]),('placed',b[b.observed]),('D',b[b.D])]:
   for keys in ([CEL,CP+['field']]if pool=='main'else [CEL]):
    std.extend([dict(pool=pool,**v) for v in balanced(t,stage,keys)])
   for j,k in t.groupby('h0'):
    decomp.append(dict(pool=pool,stage=stage,group=j,n=len(k),**{v:int(k[v].sum())for v in ['national','observed','missing','S','O','A','D','D_to_H','D_to_U','all_to_H','all_to_U']}))
 csvout(cols,'directions');csvout(ww,'direction_tests');csvout(g,'by_group');csvout(std,'balanced');csvout(decomp,'unbalanced')
 print(pd.DataFrame(cols).iloc[:,:20].to_string(index=False))
if __name__=='__main__':main()
