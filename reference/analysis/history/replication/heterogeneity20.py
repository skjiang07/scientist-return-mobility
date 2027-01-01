from timing20 import *
from support20 import support
def bygroup():
 d=frame()
 lookup=d.drop_duplicates('field').set_index('field').dom
 assert d.field.map(lookup).eq(d.dom).all()
 e=readp('fields',root=R/'compact')
 labels={int(x['id'].split('/')[-1]):x['display_name'] for x in e.domain}
 rows=[]
 for r in 'OGP':
  for bb in ['C1','C2','C3']:
   t=rd(bb+'_'+r,R)
   if bb in ['C1','C2']:t['dom']=t.field.map(lookup)
   t['unit']=1
   if bb=='C1':t['m']=t.ex;t['v']=t.n;t['k']=t.n
   elif bb=='C2':t['m']=t.change;t['v']=t.w;t['k']=t.N0+t.N1
   else:t['m']=t.c*100;t['v']=t.w;t['k']=t.n
   for col in ['dom','period','orig']:
    for v,q in t.groupby(col):
     m=np.average(q.m,weights=q.v)
     if col!='orig':
      z=fit(q.m,q.v,q.orig);u=wild(q.m,q.v,q.orig,reps=19999)
     else:z=dict(est=m);u={}
     row=dict(rule=r,comparison=bb,by=col,label=labels.get(v,v) if col=='dom'else v,cells=len(q),N=int(q.k.sum()),W=q.v.sum(),**z,**u)
     rows.append(row)
 t=pd.DataFrame(rows);table(t,'domain_period_country')
 print(t[(t.rule=='O')&(t['by']!='orig')][['comparison','label','N','G','mid','lower','upper']].round(2).to_string(index=False),flush=True)
def strict_support():
 q=pd.read_pickle(R/'counts10.pkl')
 q['nb']=np.floor(np.log2(1+q.nO))
 q['sb']=np.floor(np.log2(1+q.sO))
 out=[]
 for r in ('O','P'):
  keys=K0+['h0','nb','sb']
  for x,name in [(q,'factor2_linkbar'),(q[q.lag],'both_years')]:
   a=support(x,r,keys,alt='nocontacts')
   b=cond(x,r,keys,alt='nocontacts',nmc=20000)
   assert (a.any_flip==b.varies).all()
   for desc,t in [('all',np.repeat(True,len(b))),('two_places',b.n0>=2),('variable_total',a.mx>a.mn)]:
    y=b[t];out.append(dict(rule=r,scenario=name,subset=desc,**condstat(y),**wild(y.ex,y.n,y.orig)))
 t=pd.DataFrame(out);table(t,'strict_C1_support')
 print(t[['rule','scenario','subset','n','vary','G','mid','lower','upper']].round(2).to_string(index=False),flush=True)
def standard():
 d=pd.read_pickle(R/'geo_all.pkl')
 rows=[]
 # Post-stratify existing C1 contrasts, keeping the observed destination reference fixed.

 for r in ('O','G'):
  a=rd('C1_'+r,R)
  p=d[~d[r]].copy()
  lookup=d.drop_duplicates('field').set_index('field').dom
  a['dom']=a.field.map(lookup)
  for key in [['orig'],['orig','period','dom'],K0]:
   q=a.merge(p.groupby(key).size().reset_index(name='all_n'),on=key)
   q['w_adj']=q.n*q.all_n/q.groupby(key).n.transform('sum')
   t=wild(q.ex,q.w_adj,q.orig)
   rows.append(dict(rule=r,scenario='+'.join(key),n=len(p),supported=round(q.w_adj.sum()),complete_pool=q.n.sum(),max_weight=(q.w_adj/q.n).max(),**t))
 t=pd.DataFrame(rows);table(t,'origin_mix_standardized')
 print(t.round(2).to_string(index=False))
if __name__=='__main__':bygroup();strict_support();standard()
