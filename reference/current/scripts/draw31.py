"""Build the new vector figures and their workbook rows from anonymous aggregates.
Run python scripts/draw31.py, with matplotlib, pandas, numpy and Arial installed.
All coordinates and line widths are in points. No interactive input is needed."""
from pathlib import Path
import sys,os,shutil,json,math,pandas as pd,numpy as np
from functools import lru_cache
import matplotlib as mp
mp.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm,patches as pat
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parents[1];G=R/'aggregate';out=R/'figs'
out.mkdir(exist_ok=True)
for style in ('',' Bold',' Italic'):
 f=Path('/System/Library/Fonts/Supplemental/Arial'+style+'.ttf')
 if f.exists():fm.fontManager.addfont(str(f))
for weight in ['normal','bold']:assert 'arial' in fm.findfont(fm.FontProperties(family='Arial',weight=weight),fallback_to_default=False).lower()
K='#17252D';txt='#4E606B';linec='#B8C4CC';pale='#E2E7E9';navy='#243844'
blue,orange,grey,purple='#246FAB','#BB571C','#617787','#8455A3'
green='#087E70';warm='#F9E2CD';light='#E8EDF0';fa='#D6E8F5'
mp.rcParams.update({'font.family':'Arial','font.size':8,'text.color':K,'axes.edgecolor':K,'axes.labelcolor':K,'xtick.color':K,'ytick.color':K,'axes.labelsize':8,'axes.axisbelow':True,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.linewidth':.55,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'xtick.major.pad':2.2,'ytick.major.pad':2.5,'xtick.major.size':2,'ytick.major.size':2,'xtick.major.width':.55,'ytick.major.width':.55,'axes.unicode_minus':True,'lines.solid_capstyle':'round'})
W=178*72/25.4
legacy=json.loads((G/'legacy_figure2.json').read_text());rows={};headers=legacy[0]
def begin(h,name):
 global F,H,u
 H=h;F=plt.figure(figsize=(W/72,H/72),facecolor='white',dpi=144);u=rows[name]=[headers.copy()]
def end(f):
 F.savefig(out/(f+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Aggregate figure script','Title':f})
 F.savefig(out/(f+'.png'),dpi=180)
 if (R/'editor').exists():shutil.copyfile(out/(f+'.pdf'),R/'editor'/('si' if 'S' in f else 'main')/(f+'.pdf'))
 plt.close(F)
def star(p):return '' if p is None or not np.isfinite(p)else ''.join('*'for t in (.05,.01,.001)if p<t)
def fmt(v,p=None,d=2):return f'{v:+.{d}f}'.replace('-','−')+star(p)
def num(v,p=None,d=2):return f'{v:.{d}f}'.replace('-','−')+star(p)
def l(x,y,s,size=8,c=K,b=False,align='left',ang=0):
 F.text(x/W,1-y/H,s,fontsize=size,color=c,fontweight='bold'if b else'normal',ha=align,va='center',rotation=ang)
def title(x,y,let,s):l(x,y,let,11,K,True);l(x+14,y,s,8.9,K,True)
def box(x,y,w,h,fc,ec='none',lw=.5):
 F.add_artist(pat.Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=F.transFigure,facecolor=fc,edgecolor=ec,lw=lw))
def ln(x,y,u,v,c=txt,w=.6):
 F.add_artist(Line2D([x/W,u/W],[1-y/H,1-v/H],transform=F.transFigure,lw=w,color=c))
def leg(x,y,t,c=K,m='o',fc=None,sz=7.6):
 F.add_artist(Line2D([x/W],[1-y/H],transform=F.transFigure,linestyle='None',ms=4.2,mew=.95,mfc=(fc or c),mec=c,marker=m))
 l(x+6.3,y,t,sz)
def area(x,y,w,h):return F.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def axis(x,y,w,h,xlim,ticks,lab,zer=False):
 a=area(x,y,w,h)
 a.set(xlim=xlim,ylim=(h,0),xticks=ticks,yticks=[])
 a.spines[['left','top','right']].set_visible(False)
 a.grid(axis='x',lw=.5,color=pale)
 if zer:a.axvline(0,color=txt,lw=.7,dashes=[2.1,2.1],zorder=1.1)
 a.set_xlabel(lab,labelpad=2)
 return a
def dot(a,x,y,c=orange,m='o',fc=None,ms=4.5):
 a.plot([x],[y],marker=m,mew=.9,mec=c,mfc=fc or c,ms=ms,ls='',zorder=4,clip_on=False)
def cig(a,x,y,lo,hi,c=orange,m='o',fc=None):
 a.plot([lo,hi],[y,y],lw=1.12,color=c,zorder=2)
 for k in [lo,hi]:a.plot([k,k],[y-2.1,y+2.1],color=c,lw=.82,zorder=2)
 dot(a,x,y,c,m,fc,4.55)
def duo(a,x,y,yr,c1=green,c2=purple,m1='o',m2='s',fill=None):
 a.plot([x,y],[yr,yr],lw=1.12,c=linec,zorder=2)
 dot(a,y,yr,c2,m2,fill);dot(a,x,yr,c1,m1)
@lru_cache(None)
def get(s):return pd.read_csv(G/(s+'.csv'),keep_default_na=False,na_values=[""])
def sel(s,**cond):
 b=get(s)
 for k,v in cond.items():b=b[b[k]==v]
 assert len(b)==1,(s,cond,b.shape)
 return b.iloc[0]
def rec(panel,ms,g,r,n,v,src,ix,unit='pp',lo=None,hi=None,p=None,intv=None,ident=''):
 if intv is None:intv='95% country wild bootstrap CI' if p is not None else 'Descriptive'
 u.append([panel,ms,g,r,int(n),float(v),None if lo is None else float(lo),None if hi is None else float(hi),unit,intv,src,ix,0 if p is not None else None,p,star(p),ident])
def Fig2():
 begin(454,'Fig 2')
 title(2,8,'a','Local return outside the former institution')
 leg(54,28,'Observed',orange);leg(118,28,'Expected',orange,'o','white');l(245,28,'Excess (pp)',7.3,txt,True,'right')
 a=axis(53,42,139,76,(-.1,30),[0,10,20,30],'Regional return (%)')
 for j,lab in enumerate(['Identifier','Group','Site']):
  b=legacy[1+3*j:4+3*j];assert all(t[3]==lab for t in b)
  for r in b:u.append(['2a']+r[1:])
  y=13+j*25;l(48,42+y,lab,8,K,False,'right')
  a.plot([b[1][5],b[0][5]],[y,y],c=orange,lw=1.08)
  dot(a,b[1][5],y,orange,'o','white',4.8);dot(a,b[0][5],y,orange,'o',None,4.95)
  l(239,42+y,fmt(b[2][5],b[2][13],1),8.0,orange,True,'right')
 title(259,8,'b','No recorded link in any pairing')
 leg(339,28,'Any fit',navy,'s','white');leg(387,28,'Similar fit',orange);l(501,28,'Excess (pp)',7.3,txt,True,'right')
 a=axis(337,42,117,76,(-.3,13),[0,3,6,9,12],'Regional excess (pp)',True)
 for j,(name,lab) in enumerate(zip(['full_nofit','full','one-one','full_50'],['Any topic fit','Similar fit','One ID each','Beyond 50 km'])):
  z=sel('specialty',subset=name);y=[8.5,26.5,49,67][j];co=navy if j==0 else orange
  l(331,42+y,lab,7.8,K,False,'right')
  cig(a,z.value,y,z.lo,z.hi,co,'s'if j==0 else'o','white'if j==0 else None)
  l(500,42+y,fmt(z.value,z.p,2),7.9,co,True,'right')
  rec('2b','Regional excess without recorded links',lab,'Identifier',z.n,z.value,'specialty.csv',name,'pp',z.lo,z.hi,z.p,ident='2b.'+name)
 title(2,166,'c','Local return gap by region of departure')
 l(16,186,'2,227 returnees in 13 countries',7.75,txt);l(245,186,'Gap (pp)',7.4,txt,True,'right')
 a=axis(64,199,129,77,(-1.5,22.5),[0,5,10,15,20],'Hub minus other origins (pp)',True)
 for j,(name,lab) in enumerate(zip(['obs','expected_supply','real'],['Observed','Expected','Excess'])):
  z=sel('direct_gap',pool='main',groups='field',stat=name)
  y=[12,37,63][j];l(58,199+y,lab,7.9,K,j==2,'right')
  co=[green,grey,navy][j]
  cig(a,z.delta,y,z.wild_lo,z.wild_hi,co,['o','s','D'][j],'white' if j==1 else None)
  l(241,199+y,fmt(z.delta,z.wild_p,2),7.9,co,True,'right')
  for k,t in [('H','Hub origin'),('U','Other origin')]:rec('2c',lab,t,'Identifier',z.N,z[k],'direct_gap.csv','field / '+name+' / '+k,'%'if j<2 else 'pp')
  rec('2c',lab,'Hub minus other origin','Identifier',z.N,z.delta,'direct_gap.csv','field / '+name,'pp',z.wild_lo,z.wild_hi,z.wild_p,ident='2c.'+name)
 title(259,166,'d','Topic coverage for the same scientist')
 l(273,186,'10,595 returnees in 25 countries',7.75,txt);l(501,186,'Gap (pp)',7.4,txt,True,'right')
 a=axis(336,199,118,77,(-7,43),[0,10,20,30,40],'Hub minus other regions (pp)',True)
 for j,(name,lab)in enumerate(zip(['two_original','two_equalised'],['All organizations','Equal numbers'])):
  z=sel('paired_regions',pool='main',criterion=3,dimension='all',measure=name)
  y=[19,57][j];l(331,199+y,lab,7.6,K,False,'right')
  co=[blue,navy][j]
  cig(a,z.value,y,z.lo,z.hi,co,['o','s'][j],'white' if j else None)
  l(500,199+y,fmt(z.value,z.p,2),7.9,co,True,'right')
  for k,t in [('H','Hub'),('U','Other region')]:rec('2d',lab,t,'Organization',z.N,z[k],'paired_regions.csv',name+' / '+k,'%')
  rec('2d',lab,'Hub minus other region','Organization',z.N,z.value,'paired_regions.csv',name,'pp',z.lo,z.hi,z.p,ident='2d.'+name)
 title(2,324,'e','Topic coverage gap across 25 countries')
 leg(257,324,'All organizations',blue,'o');leg(355,324,'Equal numbers',navy,'s','white')
 t=get('coverage_countries');t=t[(t.pool=='main')&(t.criterion==3)].sort_values('delta_full',ascending=False)
 assert t.n.sum()==10595 and t.pairs.sum()==1512083 and (t.delta_full>0).sum()==25 and (t.delta_equal>0).sum()==13
 lo=math.floor(min(-1,t.delta_equal.min())/10)*10;hi=math.ceil(max(t.delta_full.max(),t.delta_equal.max())/10)*10
 a=area(38,342,461,91);a.set(xticks=np.arange(25),xticklabels=t.country,xlim=(-.55,24.55),ylim=(lo-2,hi+1),yticks=np.arange(lo,hi+1,10 if hi-lo<=85 else 20))
 a.spines[['top','right']].set_visible(False);a.grid(axis='y',color=pale,lw=.5)
 a.axhline(0,c=txt,lw=.7,dashes=[2,2]);a.set_ylabel('Hub minus other (pp)',labelpad=2)
 for i,z in enumerate(t.itertuples()):
  a.plot([i,i],[z.delta_full,z.delta_equal],color=linec,lw=1.1,zorder=2)
  dot(a,i,z.delta_full,blue,'o',None,4.25);dot(a,i,z.delta_equal,navy,'s','white',4)
  for k,v in [('All organizations',z.delta_full),('Equal numbers',z.delta_equal)]:
   rec('2e',k,z.country,'Organization',z.n,v,'coverage_countries.csv',z.country,'pp')
 end('Fig2')


def FigS7():
 begin(321,'Fig S7')
 title(2,8,'a','Excluding former institutions')
 l(83,28,'Return institution',7.8,K,True,'center');l(11,90,'Former institution',7.8,K,True,'center',90)
 cols='JKLM';assignment=[1,2,3,0]
 for j in range(4):
  l(43+19*j,42,cols[j],7.9,K,False,'center');l(26,59+19*j,cols[j],7.9,K,False,'center')
  for k in range(4):
   x=43+19*k;y=59+19*j
   ex=(j==k);loc=j//2==k//2
   box(x-9,y-9,18,18,'#F7F8F9' if ex else(warm if loc else light))
   if ex:
    for sign in (-1,1):ln(x-3,y-sign*3,x+3,y+sign*3,txt,.9)
   if assignment[j]==k:leg(x,y,'',K)
   rec('S7a',f'Former {cols[j]} / return {cols[k]}','Excluded' if ex else('Other local'if loc else'Different region'),'Example',4,int(assignment[j]==k),'Illustration','One complete assignment','Selected (1/0)',intv='Illustration only')
 ln(34,49,109,49);ln(32,51,32,125)
 for sign in (-1,1):ln(129,55-sign*3,135,55+sign*3,txt,.85)
 l(141,55,'Former institution',7.6)
 for j,(c,t)in enumerate([(warm,'Other local institution'),(light,'Another region')]):
  box(128,68+16*j,8,8,c,linec);l(141,72+16*j,t,7.6)
 leg(132,104,'One assignment',K)
 l(126,121,'9 assignments in total',7.5,txt)
 title(245,8,'b','Prior link to the observed destination')
 leg(305,28,'Linked',orange);leg(368,28,'No recorded link',orange,'s','white')
 a=axis(303,42,178,77,(0,47),[0,10,20,30,40],'Regional excess (pp)',True)
 for j,r in enumerate(legacy[10:16]):
  u.append(['S7b']+r[1:]);y=8.5+(j//2)*25.2+(j%2)*9.3
  if j%2==0:l(298,42+y+4.65,r[3],7.9,K,False,'right')
  cig(a,r[5],y,r[6],r[7],orange,'os'[j%2],None if j%2==0 else'white')
  l(306+r[7]*178/47,42+y+1.7,r[14],7.8,orange,True)
 title(2,168,'c','How much does grouping by institutional supply change the excess?')
 for x,v,ha in [(16,'Random groups preserve','left'),(177,'Mean excess (pp)','right'),(312,'Actual minus random (pp)','center'),(449,'Difference','right'),(499,'P','right')]:
  l(x,190,v,7.7,txt,True,ha)
 a=axis(204,202,186,90,(-1.8,.5),[-1.5,-1,-.5,0,.5],'Difference in regional excess (pp)',True)
 for j,(key,lab) in enumerate([('original','Group sizes'),('geometry','Sizes and origin frequencies'),('within','Sizes and exact origin mix')]):
  s='estimates_main_'+key+'_1000'
  z=sel(s,sample='all')
  y=15+j*30
  col=blue if j==0 else navy
  l(16,202+y,lab,7.85);l(177,202+y,num(z.art),8,txt,False,'right')
  cig(a,z.delta,y,z.wild_lo,z.wild_hi,col,'o'if j==0 else's',None if j==0 else'white')
  l(449,202+y,fmt(z.delta,z.wild_p),8,col,True,'right');l(499,202+y,f'{z.wild_p:.5f}',7.45,txt,False,'right')
  rec('S7c','Mean random excess',lab,'Identifier',z.N,z.art,s+'.csv','art','pp',z.draw_p025,z.draw_p975,intv='Central 95% of 1,000 partitions')
  rec('S7c','Actual minus random',lab,'Identifier',z.N,z.delta,s+'.csv','delta','pp',z.wild_lo,z.wild_hi,z.wild_p,ident='S7c.'+key)
 end('FigS7')
def FigS8():
 begin(339,'Fig S8')
 title(2,8,'a','Organization classifications in the expanded assessment')
 for x,lab,c in [(113,'Same organization',navy),(242,'Related units','#BBCAD3'),(361,'Separate organizations',orange)]:leg(x,28,lab,c,'s')
 a=area(113,41,383,94);a.set(xlim=(0,100),ylim=(94,0));a.axis('off')
 w=get('counts');assert w.n.sum()==420 and w[w.J!=w.K].n.sum()==0
 for j,(route,arm,lab) in enumerate([('O','hub','O, hub'),('O','other','O, other'),('A','hub','A, hub'),('A','other','A, other')]):
  q=w[(w.route==route)&(w.arm==arm)];n=int(q.n.sum());assert n==(150 if route=='O'else 60)
  yy=10+j*22+(7 if j>1 else 0)
  l(16,41+yy,lab,8,K,True);l(102,41+yy,f'n = {n}',7.7,txt,False,'right')
  x=0
  for k,(cl,c)in enumerate([('Same',navy),('Related','#BBCAD3'),('Separate',orange),('Unclear',grey)],1):
   cnt=int(q[q.J==k].n.sum());wd=100*cnt/n
   if cnt:
    a.barh(yy,wd,left=x,height=16.5,color=c,edgecolor='white',linewidth=.5)
    a.text(x+wd/2,yy,str(cnt),ha='center',va='center',weight='bold',size=7.7,color=K if k==2 else 'white')
   x+=wd
   rec('S8a',cl,lab,'Expanded review',n,cnt,'counts.csv',route+'/'+arm+'/category '+str(k),'cases')
  assert np.isclose(x,100)
 title(2,158,'b','Hub gap in local returns to separate organizations')
 leg(16,178,'Lower endpoint',blue);leg(112,178,'Upper endpoint',orange,'s','white')
 l(387,178,'Estimate',7.5,txt,True,'right');l(498,178,'Resampling range',7.5,txt,True,'right')
 a=axis(126,192,205,114,(-12,24),[-10,-5,0,5,10,15,20],'Hub minus other origins (pp)',True)
 for j,(model,lab)in enumerate([('balance','Balanced origins'),('count','Adjust for count'),('supply','Count and size')]):
  l(16,192+19+j*38,lab,7.9,K,j==0)
  for k,key in enumerate(['lower','upper']):
   z=sel('weighted_bounds',model=model,legacy='legacy_unrestricted',rule='paired',bound=key)
   co=[blue,orange][k];y=12+j*38+k*14;v=z.estimate_pp;lo=z.countries_and_design_q025;hi=z.countries_and_design_q975
   cig(a,v,y,lo,hi,co,['o','s'][k],'white' if k else None)
   l(387,192+y,fmt(v),8,co,True,'right')
   l(498,192+y,f'[{num(lo)}, {num(hi)}]',7.7,txt,False,'right')
   rec('S8b','Separate organizations, '+key,lab,'Paired labels',10258,v,'weighted_bounds.csv',model+' / '+key,'pp',lo,hi,intv='2.5th and 97.5th percentiles per endpoint')
 end('FigS8')
if __name__=='__main__':
 for name,fn in [('Fig2',Fig2),('FigS7',FigS7),('FigS8',FigS8)]:
  if len(sys.argv)==1 or name in sys.argv[1:]:
   fn();print(name,'complete')
 (out/'rows.json').write_text(json.dumps(rows,ensure_ascii=False,indent=1,allow_nan=False,default=lambda t:t.item())+'\n')
