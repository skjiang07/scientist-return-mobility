from clean29 import *
def coverage(g,q,d,counts):
 ins=pd.read_parquet(R/'rebuilt/private/people/institutions.pq',columns=['i','cc','name','city']).set_index('i')
 t=g.explode('inst').dropna(subset=['inst']).join(ins,on='inst')
 t=t[t.cc==t.orig].copy()
 for k in ['raw','safe']:t[k+'match']=[int((' '+token(v)+' ') in (' '+token(q)+' '))for v,q in zip(t.name,t[k])]
 v=t.groupby(['a','when','inst'])[['rawmatch','safematch']].max()
 mt=0
 for (a,w,i),f in v.iterrows():
  if f.rawmatch and any(' '+token(ins.loc[i,'name'])+' 'in ' '+token(s)+' ' for s in d[a,w]):mt+=1
 out=dict(cases=int(g.a.nunique()),periods_with_text=len(d),paper_year_records=len(q),n_distinct_papers=int(g.wid.nunique()),eligibility=q.kind.value_counts().to_dict(),printed_distinct=int(len(g.drop_duplicates(['a','raw','when']))),**dict(counts),units_with_printed_address=len(v),literal_original_labels=int(v.rawmatch.sum()),literal_labels_remaining_in_display=int(mt),assigned_units_no_remaining_line=int(t.assign(keep=t.safe.str.len()>3).groupby(['a','when','inst']).keep.any().eq(False).sum()),markers_in_final_display=sum(bool(check(s))for v in d.values()for s in v))
 print(out)
 print('max given',max(len(v) for v in d.values()))
 jwrite(AU/'evidence_quality.json',out)
 if out['literal_original_labels']!=mt:
  w=t[t.rawmatch.gt(t.safematch)]
  for i,r in w.drop_duplicates(['inst']).head(14).iterrows():
   def disguise(s):return re.sub(r'[^\W\d_]+',lambda x:x[0]if org.search(x[0])else 'x'*len(x[0]),s)
   print(disguise(r['name'])[:72],disguise(r.raw)[:63],disguise(r.safe)[:37])
 return out
if __name__=='__main__':
 u,g,q,d,counts=pools()
 coverage(g,q,d,counts)
