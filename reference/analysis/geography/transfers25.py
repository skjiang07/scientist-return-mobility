"""Broader domestic comparisons after diagnosing limited strict support.
Four consecutive single-region publication years, with an internal move between years 2 and 3.
This is an auxiliary mobility reference. Calendar and career windows differ from those of returnees.
"""
from base25 import *
def make():
 m=read('movers',['a']);db=dbnew();blocks=[]
 for j in range(64):
  v=db.sql(f"""with temp as (select a,orig,r,y,fields,
     lag(r,3) over w as p0, lag(r,2) over w as pre, lag(r,1) over w as post,
     lag(y,3) over w as yp, lag(fields,3) over w | lag(fields,2) over w as subject
     from read_parquet('{WORK}/ay/{j:02d}.pq')
     window w as (partition by a order by y))
   select a,orig,p0,r,y,subject from temp
     where yp=y-3 and pre=p0 and r=post and r<>p0
     order by a,y""").df()
  v=v[~v.a.isin(m.a)]
  blocks.append(v[v.p0.map(rc()).str[:2].eq(v.orig)])
 raw=pd.concat(blocks,ignore_index=True)
 db.close()
 printlog('Domestic windows',len(raw),raw.a.nunique(),raw.orig.nunique())
 assert not raw.duplicated(['a','y']).any()
 raw.to_parquet(private('aux_moves'),index=False)
def grouped():
 tr=pd.read_parquet(private('aux_moves'))
 r=pd.read_parquet(private('peer_cases'))
 r=r[r.D].copy()
 st=ranked(active5());st=st[st.hub==1][['orig','period','r']].assign(hub=1)
 db=dbnew()
 db.register('tr',tr);db.register('x',r);db.register('h',st)
 out=[];by=[];hold={};comparisons=[]
 for era in ('pre','current'):
  for f in ['subject','all','field']:
   year='x.B-1' if era=='pre' else 'x.L'
   comp='true' if f=='all'else f'(x.{f}>0 and ((tr.subject >> x.{f}::int) & 1)=1)'
   # retain at most one matching domestic transition per author per focal case
   yy=db.sql(f"""select rid0, count(*) as seen, sum(ismain) as hubs from(
    select x.rid0,tr.a,coalesce(h.hub,0) as ismain
     from x join tr on tr.p0=x.p0 and tr.orig=x.orig and tr.y between {year}-4 and {year} and {comp}
     left join h on h.orig=x.orig and h.r=tr.r and h.period=x.period
     qualify row_number() over(partition by x.rid0,tr.a order by tr.y desc)=1)
   group by rid0 order by rid0""").df()
   z=r.merge(yy,how='left',validate='one_to_one').fillna({'seen':0,'hubs':0})
   z['prob']=z.hubs/z.seen
   hold[era,f]=z.set_index('rid0').sort_index()
   for pool,all0 in z.groupby('cohort'):
    for minimum in [1,5,20]:
     for group,k in [('U',all0[all0.h0==0]),('H',all0[all0.h0==1]),('D',all0)]:
      w=k[k.seen>=minimum]
      if not len(w):continue
      a=dict(pool=['main','second'][pool],exposure=era,subject=f,minimum=minimum,scope=group,eligible=len(k),covered=len(w),D_cases=int(w.h1.sum()),median_comparators=w.seen.median(),actual=100*w.h1.mean(),expected=100*w.prob.mean(),**avg(w.orig,w.h1-w.prob))
      out.append(a)
      if pool==0 and minimum==5 and f=='subject' and group=='U':
       by.extend([dict(exposure=era,orig=cc,n=len(v),placed=(v.seen>=5).sum(),actual=100*v[v.seen>=5].h1.mean(),expected=100*v[v.seen>=5].prob.mean())for cc,v in k.groupby('orig')])
 for era in ('pre','current'):
  t=hold[era,'subject'];r0=hold[era,'all'];assert t.index.equals(r0.index)
  for pool in [0,1]:
   for k in [1,5,20]:
    ok=t.cohort.eq(pool)&t.h0.eq(0)
    kept=ok&t.seen.ge(k);sample=ok&r0.seen.ge(k)
    assert (~kept|sample).all()
    for grp,sel in [('common',kept),('lost',sample&~kept),('unmatched',ok&~sample)]:
     x=t[sel]
     if len(x)==0:continue
     for mode,base in [('all',r0.prob[sel]),('subject',t.prob[sel]),('control_shift',t.prob[sel]-r0.prob[sel])]:
      if grp!='common' and mode!='all' or grp=='unmatched':continue
      value=(x.h1-base) if mode!='control_shift' else base
      comparisons.append(dict(era=era,pool=['main','second'][pool],minimum=k,sample=grp,model=mode,n=len(x),obs=100*x.h1.mean(),control=100*base.mean() if mode!='control_shift' else np.nan,**avg(x.orig,value)))
 csvout(comparisons,'domestic_common')
 db.close()
 a=csvout(out,'domestic_transfers');csvout(by,'domestic_coverage')
 print(a.query("pool=='main' and scope=='U' and minimum==5")[['exposure','subject','covered','clusters','median_comparators','actual','expected','value','lo','hi','p']].round(3).to_string(index=False))
if __name__=='__main__':
 make();grouped()
