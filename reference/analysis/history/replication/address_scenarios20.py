from timing20 import *
def classify(q):
 t=readp('readings',root=R/'addresses').set_index("a").loc[q.a].reset_index()
 A=np.asarray(q.S&~q.O)
 model=q.a.map(rd('model',R/'addresses').set_index('a').outcome).fillna('not readable')
 readable=t.former_before&t.new_L
 def rule(same):
  return np.where(same,'same',np.where(readable,'different','not readable'))
 s1=t.former_group_L|t.new_group_before
 s2=t.former_L_c|t.new_before_c
 s3=s2|t.former_group_L_c|t.new_group_before_c|t.same_group
 q=q.copy()
 for k,v in {'program':rule(s1),'corrected':rule(s3),'model':model,'names':rule(s2)}.items():q[k]=np.where(A,v,'outside_A')
 return q
def tests():
 q=classify(pd.read_pickle(R/'counts10.pkl'))
 subset=q[q.S&~q.O]
 assert len(subset)==1798 and (subset.program=='different').sum()==1008
 tab=[]
 m=rd('printed_address_readings',H/'results')
 for c in ['program','corrected','names']:
  for label,z in [('all',subset),('hub',subset[subset.h0==1]),('other',subset[subset.h0==0])]:
   cut=m[(m['sample']=='main')&(m.reader==('corrected_names'if c=='names'else c))&(m.group==label)]
   assert len(cut)==1 and sum(z[c]=='different')==cut.different.iloc[0]
   for a,b in product(['same','different','not readable'],repeat=2):
    tab.append([c,label,a,b,len(z[(z[c]==a)&(z.model==b)])])
 table(pd.DataFrame(tab,columns=['reader','group','rule','model','n']),'address_readers_cross')
 A=(q.S&~q.O)
 q['ln']=np.log1p(q.nO);q['ls']=np.log1p(q.sO)
 codes={'OpenAlex_ID':A,'program':q.program.eq('different'),'model':q.model.eq('different'),'corrected_program':q.corrected.eq('different'),'corrected_names':q.names.eq('different')}
 for c in ['program','corrected','names']:
  lo=q[c].eq('different')&q.model.eq('different')
  hi=A&~(q[c].eq('same')&q.model.eq('same'))
  codes[c+'_consensus_different']=lo
  codes[c+'_lower_assuming_concordance']=np.where(q.h0==1,lo,hi)
  codes[c+'_upper_assuming_concordance']=np.where(q.h0==1,hi,lo)
 out=[]
 for l,vals in codes.items():
  d=balance(q.assign(A=100.*vals))
  assert len(d)==10258
  for ctrl in [[],['ln'],['ln','ls']]:
   if 'assuming' in l and ctrl:continue
   b=regression(d,ctrl)
   rates={f'level_{h}':np.average(z.A,weights=z.w)for h,z in d.groupby('h0')}
   out.append(dict(route=l,all_different=int(np.sum(vals)),**rates,**b))
 a=pd.DataFrame(out)
 print(a[a.controls=='none'][['route','all_different','level_0','level_1','adjusted','low','high']].round(2).to_string(index=False))
 table(a,'address_C3_scenarios')
 # Hold organisation-level expected frequency fixed. Compute how much reclassifying observed cases alone adds to O levels in the address-based C2.
 rows=[]
 for rule in ['program','corrected','names','model']:
  stay=(~q.G & (~A | q[rule].eq('different')))
  z=q.assign(extra=~stay&~q.G,stay=stay)
  t=z.groupby(K0+['late']).agg(ns=('stay','sum'),n=('a','size'),reclass=('extra','sum'),pct=('extra','mean')).unstack().dropna()
  t=t[t.ns.min(axis=1)>=2];wt=t.ns.min(axis=1)
  mid=[np.average(t.pct[j]*100,weights=wt)for j in (0,1)]
  rows.append(dict(reader=rule,n=t.n.sum().sum(),nfree=t.ns.sum().sum(),additional_in_O=t.reclass.sum().sum(),increment_early=mid[0],increment_late=mid[1],increment_change=mid[1]-mid[0]))
 out=pd.DataFrame(rows);print(out.round(3).to_string(index=False))
 table(out,'address_C2_asymmetry')
if __name__=='__main__':tests()
