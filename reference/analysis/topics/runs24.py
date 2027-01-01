"""Sensitivity families. The primary extension is 'joint'. Alternative estimates are exploratory."""
from exchange24 import *
def set_c1():
 yes={'joint':{},'unlinked':{'professional':False},'replicate':{'links':'','professional':False},'professional':{'links':''},'status':{'links':'preserve','professional':False},'status_joint':{'links':'preserve'}}
 return {
 **yes,'dual_active':dict(second='active'),'dual_size':dict(second='total'),'dual_cosine':dict(second='cos'),
 'unlinked_free':dict(links='base_nolink',professional=False),
 'joint_two_orig':dict(sub='twoorigins'),'no_links_two_orig':dict(professional=False,sub='twoorigins'),
 'joint_coauthor_only':dict(links='co'),
 'joint_exact':dict(metric='exact'),'joint_decile':dict(metric='decile'),'joint_binary':dict(metric='binary'),
 'joint_cosine':dict(feature='cos',metric='cos'),'joint_weak':dict(feature='weak'),'joint_rich':dict(feature='rich'),
 'joint_supply_median':dict(scheme_id='Fm'),'joint_supply_band':dict(scheme_id='Fb'),
 'joint_supply_med_two':dict(scheme_id='Fm',sub='twoorigins'),'joint_same_hub':dict(scheme_id='Fh'),
 'joint_return_band':dict(scheme_id='Fy'),'joint_same_age':dict(scheme_id='Fa'),'joint_same_year':dict(scheme_id='Fyear'),
 'joint_same_host':dict(scheme_id='Fhost'),
 'noties_supply_bands':dict(scheme_id='Fb',professional=False),
 'noties_supply_median':dict(scheme_id='Fm',professional=False,sub='twoorigins'),
 **{'joint_'+t:dict(sub=t) for t in ['n3','n5','n10','active','some','partial','twice','age40','age30','single','prior','early','late','atleast2topics','valid','hub','outside']},
 **{'joint_def_'+r:dict(rule=r) for r in ['group','site']},
 **{'joint_distance_'+str(k):dict(rule='site',nearest=k) for k in [10,25,50,100]},
 **{'joint_'+m:dict(mode=m)for m in ['sub','pinned','home','small','beforelast','unit','short']},
 'conditional_strict':dict(metric='exact',sub='valid+twice',rule='site',scheme_id='Fh'),
 'status_exact':dict(links='preserve',metric='exact'),'status_binary':dict(links='binary'),
 'status_site':dict(links='preserve',rule='site'),
 }
def set_hub():
 rules2={}
 for rule,sf in zip(rules,('','_group','_site')):
  for key,pooltag in zip(['D','F','Dh','Fh','Ry'],['','_F','_Dh','_Fh','_year']):
   pairs=[('initial',False,''),('joint',True,'preserve')]
   if key=='D':pairs.extend([('professional',True,''),('status',False,'preserve')])
   for what,b,l in pairs:
    rules2['hub_'+what+sf+pooltag]=dict(scheme_id=key,scope='fig4',links=l,rule=rule,professional=b)
  for alt,extra in [('exact',dict(metric='exact')),('fine',dict(metric='decile')),('binary',dict(links='binary')),('cosine',dict(feature='cos',metric='cos')),('active',dict(second='active'))]:
   rules2['hub_'+alt+sf]={**dict(scheme_id='D',scope='fig4',links='preserve',rule=rule),**extra}
 for m in ['sub','pinned','home','small','beforelast','unit','short']:
  rules2['hub_joint_'+m]=dict(scheme_id='D',scope='fig4',links='preserve',mode=m)
 return rules2
def secondlist():
 keep=['replicate','joint','unlinked','joint_exact','status_joint','joint_def_site','professional','status','joint_n3','joint_valid','joint_partial','joint_some','joint_supply_median','joint_same_hub','joint_cosine','joint_def_group','joint_supply_band']
 opts={t:z for t,z in set_c1().items() if t in keep}
 opts.update({t:z for t,z in set_hub().items() if t in ['hub_'+k+s for s in ('','_group','_site') for k in ['initial','joint','status','professional','exact','joint_F','joint_Fh']]})
 return opts
def suite(group):
 s=Study('second' if group=='second' else 'main')
 if group=='c1':opts=set_c1()
 elif group=='hub':opts=set_hub()
 elif group=='second':opts=secondlist()
 elif group=='refine':
  opts={q+'_hi':dict(**r,sweeps=45000,seed=9034)for q,r in {**set_c1(),**set_hub()}.items() if q in ['replicate','unlinked','joint','joint_exact','status_joint','hub_initial','hub_joint','hub_status','hub_professional','hub_joint_group','hub_joint_site','hub_joint_Fh','hub_joint_F','hub_exact','joint_supply_band','noties_supply_bands']}
 for tag,params in opts.items():
  s.outcome(tag,**params)
 printlog(group,'complete',len(opts))
if __name__=='__main__':
 for group in sys.argv[1:]:suite(group)
