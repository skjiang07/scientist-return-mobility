"""Exploratory hypothesis families. These are not the pre-existing paper tests."""
from groups24 import holm
from stats24 import *
def df(k):return pd.read_csv(RES/(k+'.csv'))
def main():
 c=df('main_c1').set_index('tag');h=df('main_hub').set_index('tag');a=df('main_contrasts')
 s=df('spatial_hub')
 t=df('thresholds')
 change=a.loc[a['second'].isin(['hub_initial','hub_initial_group','hub_initial_site'])].set_index('first')
 hh=['hub_joint','hub_joint_group','hub_joint_site'];qq=h.loc[hh]
 fam=[]
 for desc,z in [('local_excess',c.loc[['joint','joint_def_group','joint_def_site'],'p']),
                ('gross_gap',qq.Xraw_p),('gap_after',qq.p),('ratio_after',qq.rp),('joint_vs_base',change.loc[hh,'p'])]:
  assert len(z)==3
  fam.append(dict(family=desc,id_p=z.iloc[0],group_p=z.iloc[1],point_p=z.iloc[2],p=z.max()))
 f=pd.DataFrame(fam);f['p_holm_five']=holm(f);csvout(f,'exploratory_robustness_family')
 cut=t[(t.tag=='hub_joint')&(t.pool=='main')].copy()
 cut['holm_seven_pp']=holm(cut)
 cut['holm_seven_rr']=holm(cut[['rp']].rename(columns={'rp':'p'}))
 csvout(cut,'threshold_family')
 printlog('post-hoc Holm',f.round(6).to_dict('list'))
def alternative():
 d=load()
 vals=[]
 for tag in ['hub_initial','hub_status','hub_professional','hub_joint','hub_joint_group','hub_joint_site','hub_joint_F','hub_joint_Fh','hub_exact']:
  z=optget(tag)
  v,b=aggregates(d,z,K if tag.endswith(('_F','_Fh'))else KD)
  x=v[['ho','no','he','ne','mass']].values
  tot=x.sum(0)
  A=np.vstack([tot,tot-x])
  prop=A[:,:4]/A[:,4,None]
  odds=prop/(1-prop)
  def r4(p):return p[:,0]*p[:,3]/(p[:,1]*p[:,2])
  for typ,ratio in [('fold_ratio',r4(prop)),('odds_ratio_of_ratios',r4(odds)),('hub_multiple',prop[:,0]/prop[:,2]),('other_multiple',prop[:,1]/prop[:,3])]:
   vals.append(dict(tag=tag,scale=typ,n=len(b),**jk_ratio(ratio)))
 csvout(vals,'alternative_scales')
def timing():
 # Estimate early versus late in the same origin-period-field strata using the same min weight for each arm.
 a=Study('main');d=a.d
 c=[]
 for label,both in [('common_wider',['joint','joint']),('split',['joint_early','joint_late']),('status',['status_joint','status_joint']),('reference',['unlinked','unlinked']),('broad_link',['link_all_all','link_all_all'])]:
  z,e=[optget(k) for k in both]
  m=np.where(d.late==0,z.keep,e.keep)
  b=d[m].copy()
  b['id']=b.groupby(K).ngroup()
  b['n']=b.groupby(['id','late']).B.transform('size')
  b=b[b.groupby('id').late.transform('nunique')==2].copy()
  w=b.groupby('id').n.transform('min')/b.n
  first=(1-b.late)*w;second=b.late*w
  assert np.isclose(first.sum(),second.sum())
  for comp in ['obs','exp','diff']:
   early=100*z[comp].loc[b.index]*first;late=100*e[comp].loc[b.index]*second
   c.append(dict(pool=label,stat=comp,n=len(b),cells=b.id.nunique(),mass=first.sum(),early=early.sum()/first.sum(),late=late.sum()/second.sum(),**stat(b.orig,late-early,first)))
 csvout(c,'time_compare')
def formal():
 # Archived table and recalculation. Small differences in exchange means reflect numerical integration.
 g=Path(os.environ.get('G',Path(os.environ['PK'])/'06_图表与统计'))/'data'
 r=pd.read_csv(g/'hub_scales_official.csv')
 v=r[(r.rule=='O')&(r['keys']=='dom')&(r.scenario=='official')].set_index('metric')
 q=pd.read_csv(g/'main_comparisons.csv').query("rule=='identifier'").set_index('id')
 z=df('main_hub').set_index('tag').loc['hub_initial']
 a=df('main_c1').set_index('tag').loc['replicate']
 rec=[]
 def add(l,measure,old,new):
  rec.append(dict(source=l,quantity=measure,archived=old,recomputed=new,change=new-old))
  assert abs(new-old)<.02
 for name,col in [('difference_observed','raw'),('difference_expected','expected'),('difference_excess','value'),('hub_expected','hubbase'),('nonhub_expected','nonbase')]:
  add('hub_scales_official',name,v.at[name,'value'],z[col])
 add('main_comparisons','C1.main',q.at['C1.main','value'],a.value)
 add('main_comparisons','C3.main',q.at['C3.main','value'],z.raw)
 b=pd.read_csv(g/'hub_departures.csv').set_index('outcome')
 p=df('denominators');p=p[(p['rule']=='identifier')&(p['pool']=='departures')].set_index('target')
 for old,new in [('observed_A','A'),('observed_S','S'),('observed_O','O'),('returned','national'),('observed_D','D')]:add('hub_departures',old,b.at[old,'mid'],p.at[new,'value'])
 csvout(rec,'archive_check')
if __name__=='__main__':main();alternative();timing();formal()
