"""Independent reconstruction from aggregate tables. This script needs only the Python standard library."""
from pathlib import Path
import csv,math,statistics,hashlib,sys,json,zipfile,itertools
R=Path(__file__).resolve().parents[1];D=R/'aggregate'
def data(s):
 with open(D/(s+'.csv'),encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sel(s,**keys):
 d=[r for r in data(s)if all(r[k]==str(v)for k,v in keys.items())]
 assert len(d)==1,(s,keys,len(d));return d[0]
def test(a,b,t=1.e-7):
 assert math.isclose(float(a),float(b),rel_tol=1.e-9,abs_tol=t),(a,b)
def weighted(z,key):return sum(int(r['n'])*float(r[key])for r in z)/sum(int(r['n'])for r in z)
def pstar(p):return ''.join('*' for k in (.05,.01,.001)if float(p)<k)
def confirm():
 for a in [sel('direct_gap',pool='main',groups=q,stat=v) for q in ('field','domain') for v in ('obs','coarse','real','change','expected_hub','expected_supply')]:
  test(float(a['H'])-float(a['U']),a['delta'])
 for support in ['field','domain']:
  y={z['stat']:z for z in data('direct_gap')if z['groups']==support}
  for measure in ['H','U','delta']:
   get=lambda key:float(y[key][measure])
   test(get('obs')-get('expected_supply'),get('real'))
   test(get('obs')-get('expected_hub'),get('coarse'))
   test(get('real')-get('coarse'),get('change'))
  print('Figure 3d / Supplementary Table 53',support,y['obs']['N'],*(round(float(y[n]['delta']),5)for n in ['obs','expected_supply','real']),'P',y['real']['wild_p'])
 for pool,thresh in itertools.product(['main','second'],[3,8]):
  z=[u for u in data('coverage_countries')if u['pool']==pool and u['criterion']==str(thresh)]
  assert len(z)==len({u['country']for u in z})
  for rr in z:
   test(float(rr['delta_equal'])-float(rr['delta_full']),rr['change'])
  for mode,key in [('two_original','delta_full'),('two_equalised','delta_equal')]:
   real=sel('paired_regions',pool=pool,criterion=thresh,dimension='all',measure=mode)
   assert sum(int(q['n'])for q in z)==int(real['N'])
   assert sum(int(q['pairs'])for q in z)==int(real['pairs'])
   test(len(z),real['G'])
   for v in ('H','U'):test(weighted(z,mode+'_'+v),real[v])
   test(weighted(z,key),real['value'])
   test(statistics.mean(float(q[key])for q in z),real['country_equal'])
   test(sum(float(q[key])>1e-9 for q in z),real['pos'])
   test(sum(float(q[key])< -1e-9 for q in z),real['negative'])
   drops=[weighted([row for row in z if row['country']!=b['country']],key) for b in z]
   test(min(drops),real['loo_min']);test(max(drops),real['loo_max'])
  test(weighted(z,'change'),sel('coverage_changes',pool=pool,criterion=thresh)['value'])
  print('Figure 3e,f / Supplementary Table 54',pool,thresh,*(round(weighted(z,k),5) for k in ['delta_full','delta_equal','change']))
 for dimension in ['field','period','hub']:
  z=[t for t in data('paired_regions')if t['pool']=='main'and t['criterion']=='3'and t['dimension']==dimension]
  for k in ['two_original','two_equalised']:
   group=[dict(n=p['N'],**p)for p in z if p['measure']==k]
   assert sum(int(t['N'])for t in group)==10595
   test(weighted(group,'value'),sel('paired_regions',pool='main',criterion=3,dimension='all',measure=k)['value'])
 for s in sorted(D.glob('estimates_*csv')):
  x=sel(s.stem,sample='all')
  # These files contain one excess per simulated partition, not per person.
  name=s.stem.replace('estimates_','draws_')
  if (D/(name+'.csv')).exists():
   q=data(name)
   vals=[float(next(iter(t.values())))for t in q] if len(q[0])==1 else [float(t['value'])for t in q]
   test(len(vals),x['draws']);test(statistics.mean(vals),x['art'])
   test(sum(t<=float(x['actual']) for t in vals),x['n_left'])
  test(float(x['actual'])-float(x['art']),x['delta'])
  test(float(x['coarse'])-float(x['actual']),float(x['loss_fixed_real'])+float(x['loss_retained_real']))
  test(float(x['coarse'])-float(x['art']),float(x['loss_fixed_art'])+float(x['loss_retained_art']))
  test(float(x['expected_art'])+float(x['art']),float(x['obs']))
  for lab in ['coarse','actual']:
   assert float(x[lab])>0
 print('Supplementary Figure 7 and Supplementary Tables 47 to 51 checked.')
 votes=data('counts')
 assert sum(int(t['n'])for t in votes)==420
 assert sum(int(t['n'])for t in votes if t['J']!=t['K'] or t['J']=='4')==0
 assert sum(int(t['N'])for t in data('assessment_frame'))+128==5622
 for r in data('assessment_frame'):
  vals=[z for z in votes if z['arm']==r['arm'] and z['route']==r['route']]
  test(sum(int(z['n'])for z in vals),r['n'])
  sep=sum(int(z['n'])for z in vals if z['J']=='3')
  print('Supplementary Table 58',r['route'],r['arm'],sep,'of',r['n'],'separate')
 for model in ['balance','count','supply']:
  keep=lambda l,e:sel('weighted_bounds',model=model,legacy=l,bound=e,rule='paired')
  z=[float(keep('legacy_unrestricted',e)['estimate_pp']) for e in ['lower','upper']]
  assert z[0]<z[1]
  for lab in ['old_labels_kept','old_vote_bridge']:
   v=float(keep(lab,'lower')['estimate_pp']);test(v,keep(lab,'upper')['estimate_pp']);assert z[0]<=v<=z[1]
  for e in ['lower','upper']:
   a=keep('legacy_unrestricted',e);lo=float(a['countries_and_design_q025']);hi=float(a['countries_and_design_q975'])
   if model=='balance':assert lo>0 and hi>0
   else:assert lo<0<hi
  print('Supplementary Tables 59 and 60',model,*(round(a,3)for a in z))
 for v in data('return_associations'):
  if v['outcome']=='S':
   m={k:v[k]for k in ['pool','sample','reference','scale','specification']}
   test(v['value'],sum(float(sel('return_associations',outcome=k,**m)['value'])for k in ('identifier','routeA')))
 w=R.parents[1]/'paper/workbook/data.json'
 if w.is_file():
  d=json.loads(w.read_text());n=0
  for tag,x in (d['figs']|d['notes31']).items():
   if tag not in ['Fig 3','Fig S7','Fig S8'] and tag not in d['notes31']:continue
   for r in x[1:]:
    if r[13]is not None:
     assert r[14]==pstar(r[-2] if tag=='Fig 3' else r[13])
     if r[6] is not None:assert (r[6]>r[12] or r[7]<r[12])==(r[13]<.05),(tag,r)
     n+=1
    elif tag in ('Fig S8','N32 Assessment'):assert not r[14]
  print(n,'raw tests and corresponding display markers checked, including repeated contrasts.')
 print('Aggregate checks passed. Individual records and the private sampling key are not needed for these checks.')
if __name__=='__main__':confirm()
