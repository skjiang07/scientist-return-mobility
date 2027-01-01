from stress20 import *
def construct():
 d=pd.read_pickle(R/'geo_all.pkl').copy()
 cols=['a','lastA','prevA','L','B','a0']
 db=dbprep()
 db.register('sample',d[cols])
 t=db.sql(f"""with target as (
 select a, wid, y, y in (prevA,lastA) as old, y=L as last, y=L-1 as first,y>=B and y<=L-2 as earlier,
          y=lastA as final_old,y=prevA as pre_old
 from sample join paper_list using(a) where y in (prevA,lastA) or y between B and L)
 select distinct p.a,p.y,p.old,p.last,p.first,p.earlier,p.final_old,p.pre_old,j.i,j.r
 from target p join read_parquet('{U}/paper_authors/*.pq') j on p.a=j.j and p.wid=j.wid
 where j.i>0""").df()
 db.close()
 e=readp('institutions');e=e[e.rprimary>0];ge=e.set_index('i').rprimary.to_dict();fam=e.set_index('i').family.to_dict();pos=loc(e)
 # t.r is a whole-author-byline field. Use the raw institution i and its own rprimary instead.
 assert (t.i>0).all()
 for nm,flag in [('w0','old'),('w1','last'),('wL1','first'),('wbetween','earlier'),('wlast','final_old'),('wprev','pre_old')]:
  ids=t[t[flag]].groupby('a').i.agg(frozenset).to_dict()
  d[nm]=[ids.get(i,frozenset())for i in d.a]
 d.to_pickle(R/'direct_set.pkl')
 q=d[d.known].copy()
 for s,tmp in [('f','w0'),('t','w1')]:
  print(s,len(q),sum(a!=b for a,b in zip(q[s],q[tmp])),sum(bool(a-b)for a,b in zip(q[s],q[tmp])),sum(bool(b-a)for a,b in zip(q[s],q[tmp])),flush=True)
 e1=[any(ge.get(i)!=z for i in v) for z,v in zip(q.p0,q.w0)]
 e2=[any(ge.get(i)!=z for i in v) for z,v in zip(q.p1,q.w1)]
 q['profile_eq_old']=[x==y for x,y in zip(q.w0,q.f)]
 q['profile_eq_new']=[x==y for x,y in zip(q.w1,q.t)]
 q['work_overlap']=[bool(u&v) for u,v in zip(q.w0,q.w1)]
 q['work_earlier_dest']=[bool(u&v) for u,v in zip(q.w1,q.wbetween)]
 q['work_earlier_old']=[bool(u&v) for u,v in zip(q.w0,q.wbetween)]
 q['locoldok']=~np.array(e1);q['locnewok']=~np.array(e2)
 q['route']=np.select([q.O,q.S],['O','A'],default='D')
 summary=q.groupby('route')[['profile_eq_old','profile_eq_new','work_overlap','work_earlier_old','work_earlier_dest','locoldok','locnewok']].sum()
 summary['n']=q.groupby('route').a.size()
 print(summary.to_string(),flush=True)
 table(summary.reset_index(),'work_affiliations')
def reroute(z,old,new,p0,p1,strict=True):
 e=readp('institutions');e=e[e.rprimary>0];ge=e.set_index('i').rprimary.to_dict();fam=e.set_index('i').family.to_dict();pos=loc(e)
 q=z[(z[p0]>0)&(z[p1]>0)].copy()
 q['p0']=q[p0];q['p1']=q[p1]
 for s,w,pp in [('f',old,'p0'),('t',new,'p1')]:
  q[s]=[frozenset(i for i in y if ge.get(i)==p) for p,y in zip(q[pp],q[w])]
  good=q[s].map(len)>0
  if strict:good&=np.array([a==b for a,b in zip(q[s],q[w])])
  q=q[good].copy()
  q[s+'g']=q[s].map(lambda g:frozenset(fam[i]for i in g))
  q[s+'s']=q[s].map(lambda g:frozenset(pos[i]for i in g))
 q['O']=[bool(u&v)for u,v in zip(q.f,q.t)]
 q['G']=[bool(u&v)for u,v in zip(q.fg,q.tg)]
 q['P']=q.G|np.array([bool(u&v)for u,v in zip(q.fs,q.ts)])
 q['S']=q.p0==q.p1
 t=readp('active_authors',root=R/'compact')
 ranks={}
 for per,y in enumerate((1998,2005,2012)):
  g=t[t.y.between(y-5,y-1)].groupby(['cc','rid']).authors.sum().reset_index().sort_values(['authors','rid'],ascending=[False,True])
  for _,x in g.groupby('cc'):
   for j,k in enumerate(x.rid):ranks[per,int(k)]=int(j<math.ceil(.2*len(x)))
 q['h0']=[ranks.get((k,r),0)for k,r in zip(q.period,q.p0)]
 assert ((q.h0==z.loc[q.index,'h0'])|(~q.known)).all()
 return q.reset_index(drop=True)
if __name__=='__main__':
 construct()
 z=pd.read_pickle(R/'direct_set.pkl');d=z[z.known]
 cells=[]
 for old,new,p0,p1,name,group,rules in [('w0','w1','p0','p1','direct_paper',d,'OGP'),('wlast','w1','rB','p1','one_origin_year',z,'OGP'),('w0','wL1','p0','rC','first_return_year',z,'O'),('wlast','wL1','rB','rC','both_adjacent',z,'O')]:
  q=reroute(group,old,new,p0,p1)
  print(name,'in original',q.known.sum(),'added',len(q[~q.known]),flush=True)
  for r in rules:
   if (~q.S&q[r]).any():continue
   row=trial(q,name,r,seed=33030,focus=True)
   row['added']=len(q[~q.known]);row['lost']=len(d)-q.known.sum()
   cells.append(row)
   table(pd.DataFrame(cells),'paper_and_years')
