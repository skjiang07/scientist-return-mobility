"""Paired origin/return checks with directly observed address strings."""
from core26 import *
def side(g,k,when):
 x=g[g['when'].isin(when)]
 r=x[x[k]!=0].groupby('a')[k].agg(['min','max'])
 z=pd.DataFrame(index=x.groupby('a').size().index)
 z['raw']=x.groupby('a').available.max()
 z['r']=r['max'].where((r['min']>0)&(r['max']==r['min']),-1)
 z['r']=z.r.fillna(0).astype(int)
 z['years']=x[x[k]>0].groupby('a').y.nunique().reindex(z.index).fillna(0)
 z['multi']=x.groupby('a').wid.size()>x.groupby('a').wid.nunique()
 return z
def calc():
 x=pd.read_parquet(R/'private/decoded.pq')
 m=[];s=[];f=[]
 for pool in ['main','second']:
  d=load(pool)
  d=d[['a','p0','p1','h0','h1','orig','period','path','D','dom','k']].copy()
  z=x[x.a.isin(d.a)]
  assert z.a.nunique()==len(d)
  for key,k,o,e,ys,ys2 in [('core','place',['old'],['L'],1,1),('cities','city',['old'],['L'],1,1),('old2','place',['old'],['L'],2,1),('prev','place',['old'],['L1'],1,1),('both2','place',['old'],['L','L1'],2,2)]:
   a=side(z,k,o).add_suffix('0');b=side(z,k,e).add_suffix('1')
   dat=d.join(a,on='a').join(b,on='a')
   assert len(dat)==len(d)
   dat['ok0']=dat.r0.gt(0)&dat.years0.ge(ys)
   dat['ok1']=dat.r1.gt(0)&dat.years1.ge(ys2)
   dat['ok']=dat.ok0&dat.ok1
   dat['multi']=dat.multi0|dat.multi1
   dat['contrib']=np.where(dat.orig.isin(['IN','JP','KR']),dat.orig,'others')
   dat['loc_class']=np.where(dat.D,'D','S')
   for var in ['all','loc_class','path','contrib','multi','orig','dom','period'] if key=='core' else ['all']:
    for lab,v in ([('all',dat)] if var=='all' else dat.groupby(var)):
     w=v[v.ok]
     m.append(dict(pool=pool,rule=key,group=var,level=lab,n=len(v),text0=int(v.raw0.sum()),text1=int(v.raw1.sum()),conflict0=int((v.r0<0).sum()),conflict1=int((v.r1<0).sum()),
       usable0=int(v.ok0.sum()),agree0=int(((v.r0==v.p0)&v.ok0).sum()),usable1=int(v.ok1.sum()),agree1=int(((v.r1==v.p1)&v.ok1).sum()),
       paired=len(w),agree_both=int(((w.r0==w.p0)&(w.r1==w.p1)).sum()),agree_D=int((w.D==(w.r0!=w.r1)).sum()),
       agree_path=int(((w.D==(w.r0!=w.r1))&(hubkey(w,'r0')==w.h0)&(hubkey(w,'r1')==w.h1)).sum()),D_id=int(w.D.sum()),D_text=int((w.r0!=w.r1).sum())))
   q=dat[dat.ok].copy().reset_index(drop=True)
   assert len(q)>0
   for source,w in [('id',q),('text',q.assign(p0=q.r0,p1=q.r1))]:
    s.append(dict(pool=pool,source=source,**paired(w,key)))
    f.append(dict(pool=pool,source=source,**flow26(w,key)))
   if key=='core':
    dat[['a','r0','r1','ok','multi']].to_parquet(R/('private/check_'+pool+'.pq'),index=False)
    both=dat[(dat.r0==dat.p0)&(dat.r1==dat.p1)]
    s.append(dict(pool=pool,source='id',**paired(both,'endpoint_concordant')))
    f.append(dict(pool=pool,source='id',**flow26(both,'endpoint_concordant')))
    aa=pairframe(q);bb=pairframe(q.assign(p0=q.r0,p1=q.r1))
    assert (aa[['orig','period','n']]==bb[['orig','period','n']]).all().all()
    s.append(dict(pool=pool,source='text_minus_id',tag='difference',n=int(aa.n.sum()),cells=len(aa),**avg(aa.orig,bb.change-aa.change,aa.n)))
 a=save26(m,'place_verification');print(a[a.group=='all'][['pool','rule','n','usable0','usable1','paired','agree_both','agree_D']].to_string(index=False))
 b=save26(s,'place_concentration');print(b[['pool','source','tag','n','C0','C1','value','lo','hi','p']].round(3).to_string(index=False))
 save26(f,'place_flows')
if __name__=='__main__':calc()
