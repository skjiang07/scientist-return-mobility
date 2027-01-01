"""Curate a human-readable entry table from unrounded aggregate statistics."""
from pathlib import Path
import pandas as pd, numpy as np, os
from functools import lru_cache
D=Path(os.environ.get('S',Path(__file__).resolve().parents[1]))
F=D/'table'
@lru_cache(None)
def tbl(name):
 return pd.read_csv(F/(name+'.csv'))
def one(name,/,**conds):
 t=tbl(name)
 for key,cond in conds.items():t=t[t[key]==cond]
 assert len(t)==1,(name,conds,len(t))
 x=t.iloc[0].copy()
 x['source']=name+'.csv';x['selection']=' | '.join(str(k)+'='+str(v)for k,v in conds.items())
 return x
def star(p):
 if not np.isfinite(p):return ''
 return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else ''
def m(tag):return one('main_c1',tag=tag)
def h(tag):return one('main_hub',tag='hub_'+tag)
def comp(name,pair,end='all'):
 if pair:return one('prior_window_hub',pool='main',end=end,boundary='identifier')
 return one('prior_window_local',pool='main',end=end,selection=name)
def refresh(window,pair=False):
 if pair:return one('update_hub',pool='main',until=window,mode='both_now')
 return one('update_local',pool='main',until=window,mode='both_now',fit_fixed=True)
def space(name,pair=False):
 return one('spatial_'+('hub'if pair else'local'),pool='main',boundary='identifier',sample='fua' if name=='fua' else 'all',metric=name)
def addr(method,pair):
 return one('main_address_'+('hub'if pair else'local'),name=method+'_yes',joint=1)
def denom(target,rule='identifier',pool='departures'):
 return one('denominators',target=target,rule=rule,pool=pool)
def robustness():
 return [
 ('Primary definition','主口径',m('joint'),h('joint')),
 ('Exact topic coverage','专业分数相等',m('joint_exact'),h('exact')),
 ('Organization group','同地区组织集团合并',m('joint_def_group'),h('joint_group')),
 ('Shared coordinates merged','合并同点机构',m('joint_def_site'),h('joint_site')),
 ('Address names, initial','初始名称程序双侧筛查',addr('initial',False),addr('initial',True)),
 ('Address names, revised','修订名称程序双侧筛查',addr('revised',False),addr('revised',True)),
 ('Functional urban area','功能城市区',space('fua'),space('fua',True)),
 ('Within 50 km','地理半径 50 公里',space('km50'),space('km50',True)),
 ('Updated topic profiles','更新双方专业',refresh('departure'),refresh('departure',True)),
 ('Updated links','更新署名与合作关系',comp('all',False),comp('',True)),
 ('Updated profiles and links','同时更新专业与联系',refresh('all'),refresh('all',True)),
 ('2015 to 2019 cohort','后续五年队列',one('second_c1',tag='joint'),one('second_hub',tag='hub_joint'))]
def generate():
 rows=[]
 def add(scope,label,v,measure='',n=None):
  cc={'':['value','lo','hi','p'],'ratio':['rr','rlo','rhi','rp'],'raw':['Xraw_value','Xraw_lo','Xraw_hi','Xraw_p'],'expected':['Xexpected_value','Xexpected_lo','Xexpected_hi','Xexpected_p'],'h':['H_value','H_lo','H_hi','H_p'],'u':['U_value','U_lo','U_hi','U_p']}
  a,l,u,p=[v[s]for s in cc[measure]]
  null=float(measure=='ratio')
  assert np.isfinite([a,l,u,p]).all() and l<=a<=u
  assert ((l>null or u<null)==(p<.05)),(scope,label,a,l,u,p)
  rows.append([len(rows)+1,scope,label,n if n else v.get('n',np.nan),v.get('G',np.nan),v.get('switch',np.nan),a,l,u,p,star(p),null,v.source,v.selection,measure or 'value'])
 for tag,label in [('replicate','原稿基础口径复算'),('status','固定既有联系状态'),('status_joint','固定联系状态及专业分档'),('unlinked','排除既有联系'),('joint','排除既有联系并固定专业分档'),('noties_supply_bands','加入原地区规模分层，未限专业'),('joint_supply_band','加入原地区规模分层，固定专业'),('joint_some','限专业覆盖为正，重新分组'),('joint_valid','至少三篇、目的机构活跃、学术年龄不超过40年'),('joint_twice','连续两年可见同一回流机构'),('joint_distance_50','排除相距50公里以内的候选机构'),('joint_same_host','同一海外国家')]:
  add('地域超额 X',label,m(tag))
 for k,l in [('clear_alt','出国前与原地区其他机构无可见联系'),('positive_alternatives','实际去向和原地区可见相关专业供给')]:
  add('地域超额 X',l,comp(k,False,'departure'))
 add('地域超额 X','延长联系窗口，同时实际及原地区专业均有覆盖',comp('positive_alternatives',False))
 for tg,other in [('joint','unlinked'),('joint_supply_band','noties_supply_bands')]:
  add('X 同样本变化','专业分档后减分档前'+('，同规模分层' if 'supply'in tg else ''),one('main_contrasts',first=tg,second=other))
 for lab,rule in [('机构编号','identifier'),('机构集团','group'),('同点合并','site')]:
  for k in ['S','O','A']:
   add('已定位者的中心差',lab+' '+k,denom(k,rule,'placed'))
 for k in ['national','S','O','A','D']:add('每百名出国者中心差',k,denom(k))
 for k,t in [('initial','只限制原机构'),('professional','加专业分档'),('status','加联系状态'),('joint','共同限制')]:
  add('中心差 ΔX',t,h(k));add('倍数之比 R',t,h(k),'ratio')
 for k,t in [('h','中心超额'),('u','非中心超额'),('expected','重排基准差')]:add('共同限制',t,h('joint'),k)
 add('中心差调整变化','共同限制减基础',one('main_contrasts',first='hub_joint',second='hub_initial'))
 for name,lab,v,k in robustness()[1:]:
  add('X 稳健性',lab,v);add('中心差 ΔX 稳健性',lab,k);add('R 稳健性',lab,k,'ratio')
 for k in ['dom','period']:
  for l in ([1,2,3,4]if k=='dom'else[0,1,2]):
   r=['','生命科学','社会科学','物质科学','健康科学'][l]if k=='dom'else['1998–2004','2005–2011','2012–2014'][l]
   for group,tag,tab in [('X','joint','main_bygroup'),('中心差 ΔX','hub_joint','main_hub_bygroup')]:add(group+' 分组',r,one(tab,tag=tag,by=k,level=l))
 for lab,target in [('A','A'),('调整后超额','X')]:
  for k in ['none','count','supply','supply_profile']:add('中心差回归 '+lab,k,one('main_supply',design='all',target=target,adjustment=k))
 add('早晚回流','晚减早',one('time_compare',pool='common_wider',stat='diff'))
 df=pd.DataFrame(rows,columns=['序号','指标','口径','人数','来源国数','可改地区匹配状态人数','估计值','下限95','上限95','双侧P','星号','原假设值','来源文件','行条件','列'])
 df.to_csv(F/'00_关键结果.csv',index=False,encoding='utf-8-sig',float_format='%.12g')
 print('checks and key table',len(df))
if __name__=='__main__':generate()
