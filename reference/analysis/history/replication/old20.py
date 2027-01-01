from conf import *
def holm(p):
 p=np.array(p);idx=p.argsort()
 o=np.maximum.accumulate(p[idx]*np.arange(len(p),0,-1))
 return np.minimum(o[np.argsort(idx)],1.)
def s17():
 a=rd('revision15/results/01_primary',W).groupby('test')[['jk_p','wild_p']].max()
 b=rd('continuity16/results/01_primary',W).groupby('hyp')[['jk_p','wild_p']].max()
 c=rd('cross17/results/01_primary',W).set_index('metric')[['jk_p']]
 v=rd('cross17/results/11_wild',W).query("win=='main'").groupby('metric').wild_p.max()
 c['wild_p']=[v.X,v.Xany,np.nan,v.Xcap2]
 d=rd('network19/results/01_Holm',W).set_index('test')[['jk_p']]
 d['wild_p']=[rd('network19/results/05_joint_wild',W).wild_p.iloc[0],np.nan,rd('network19/results/26_D_inference',W).set_index('metric').wild_p.strict_rep_any,np.nan]
 z=pd.concat([a,b,c,d]).reset_index(names='index_label')
 z['round']=np.repeat(np.arange(1,5),4)
 for j,k in [('jk','wild'),('wild','jk')]:
  z[j+'_holm']=holm(z[j+'_p'].fillna(z[k+'_p']).fillna(1))
 lines=[l for l in (L/'Supplement.tex').read_text().splitlines() if re.match('^[1-4] & ',l) and (l.endswith(r'\\') or l.rstrip().endswith(r'\\')) and len(l.split(' & '))==6][-16:]
 assert len(lines)==16
 def agree(u,x):
  u=u.strip().rstrip('\\').strip()
  if u=='--':return pd.isna(x)
  if '<' in u:return x<.001
  return abs(float(u)-x)<.500001*10**-(len(u.split('.')[-1]))
 z['label']=[l.split(' & ')[1]for l in lines]
 for j,c in enumerate(['jk_p','jk_holm','wild_p','wild_holm']):
  z[c+'_ok']=[agree(s.split(' & ')[j+2],v)for s,v in zip(lines,z[c])]
 print(z[[i for i in z.columns if i.endswith('_ok')]].sum())
 print(z[['round','index_label','jk_p','jk_holm','wild_p','wild_holm']].round(5).to_string(index=False))
 z.to_csv(Z/'S17_recheck.csv',index=False)
if __name__=='__main__':s17()
