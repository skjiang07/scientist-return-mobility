from exchange20 import *
def independent_size():
 db=dbprep()
 db.execute(f"""create view moves as select a from movers where p0>0;
 create view year_source as select * from read_parquet('{R}/compact/active/*.pq') anti join moves using(a)""")
 # use hash group-by on the complete author-year instead of an ordered window
 db.execute("""create or replace temp table weights as select a,y,1.::DOUBLE/count(*) as wt from year_source group by a,y""")
 cov=db.sql("""select i,y,sum(wt) as value from year_source join weights using(a,y) group by i,y""").df()
 n=db.sql("select count(*) from weights").fetchone()[0];db.close()
 e=readp('institutions');s=readp('institution_size');s['i']=e.i.values[s.row]
 joined=cov.merge(s,on=['i','y'],how='outer',indicator=True)
 print('rebuild',n,len(cov),len(s),joined['_merge'].value_counts().to_dict(),abs(joined.value-joined.authors).max(),flush=True)
 summary=dict(person_years=n,rebuilt_bins=len(cov),in_source=len(s),rebuilt_sum=cov.value.sum(),delta_max=abs(joined.value-joined.authors).max(),delta_over_1e_7=int((abs(joined.value-joined.authors)>1e-7).sum()),unmatched=int((joined['_merge']!='both').sum()))
 js(Z/'institution_size_verify.json',summary)
 assert summary['delta_over_1e_7']==summary['unmatched']==0
def alternative_count(q,cut=10,ny=3):
 e=readp('institutions');s=readp('institution_size');s['i']=e.i.values[s.row];e['pt']=e.i.map(loc(e))
 pts=dict(zip(e.i,e.pt));items=[]
 for year,c in q.groupby('B'):
  subset=s[(s.y<year)&(s.y>=year-5)].groupby('i').authors.agg(['size','sum'])
  live=subset[(subset['sum']>=cut-1e-8)&(subset['size']>=ny)].merge(e,on='i')
  areas={int(k):f[['i','family','pt','sum']].values.T for k,f in live.groupby('rprimary')}
  for row in c.itertuples(index=False):
   i,g,p,w=areas.get(row.p0,np.zeros((4,0)))
   O=~np.isin(i,list(row.f));G=~np.isin(g,list(row.fg));P=G&~np.isin(p,[pts[k] for k in row.f if k in pts])
   items.append([row.a,int(O.sum()),len(set(g[G])),len(set(g[P])),w[O].sum(),w[G].sum(),w[P].sum()])
 a=pd.DataFrame(items,columns=['a','nO','nG','nP','sO','sG','sP'])
 return q.merge(a,on='a',validate='1:1')
if __name__=='__main__':
 independent_size()
 for cut,ny in [(10,3),(5,2),(20,4)]:
  x=alternative_count(frame(),cut,ny)
  print(cut,ny,x.groupby('h0').nO.median(),flush=True)
  x.to_pickle(R/f'counts{cut}.pkl')
