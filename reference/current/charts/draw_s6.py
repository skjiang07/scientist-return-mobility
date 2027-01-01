"""Aggregate source for Supplementary Fig. 6. Uses no private files."""
from pathlib import Path
import json,os
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager as fm
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import pymupdf as fitz
R=Path(__file__).resolve().parent
T=R/'table';D=R/'output'
for d in (D,):d.mkdir(exist_ok=True)
for face in ('',' Bold',' Italic'):
 f=Path('/System/Library/Fonts/Supplemental/Arial'+face+'.ttf')
 if f.exists():fm.fontManager.addfont(str(f))
fm.findfont('Arial',fallback_to_default=False)
ink='#17252D';muted='#4E606B';hair='#B8C4CC';grid='#E2E7E9'
teal='#087E70';purple='#8455A3';split='#F2CC87'
blue='#246FAB';orange='#B9541E'
mpl.rcParams.update({'font.family':'Arial','font.size':8,'xtick.labelsize':7.6,'ytick.labelsize':7.6,'axes.linewidth':.55,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'xtick.major.width':.55,'ytick.major.width':.55,'xtick.major.size':2.5,'ytick.major.size':0,'xtick.major.pad':2.5,'ytick.major.pad':3.4,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':muted,'axes.axisbelow':True,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'axes.unicode_minus':True})
def load(n):return pd.read_csv(T/(n+'.csv'),encoding='utf-8-sig',keep_default_na=False,float_precision='round_trip')
W=178/25.4*72;H=334
fig=plt.figure(figsize=(W/72,H/72))
def txt(x,y,v,color=ink,sz=8,bold=False,ha='left'):
 return fig.text(x/W,1-y/H,v,va='center',ha=ha,fontsize=sz,fontweight='bold' if bold else 'normal',color=color)
def title(x,y,letter,s):
 txt(x,y,letter,sz=11,bold=True)
 txt(x+14,y+.65,s,sz=9,bold=True)
def plot(x,y,w,h):
 return fig.add_axes([x/W,(H-y-h)/H,w/W,h/H])
def legend(x,y):
 for j,(nm,col,mark) in enumerate([('Program',blue,'o'),('Language model',orange,'s')]):
  xx=x+j*61
  fig.add_artist(Line2D([xx/W],[1-y/H],marker=mark,markersize=4.5,markerfacecolor=col if not j else 'white',markeredgecolor=col,markeredgewidth=.95,transform=fig.transFigure))
  txt(xx+6,y,nm,sz=7.6)
entries=[]
def emit(panel,stat,method,n,val,unit,source,ref,ci='',lo=None,hi=None,p=None):
 entries.append([panel,stat,method,'Identifier',int(n),val,lo,hi,unit,ci,source+'.csv',ref,0 if p is not None else None,p,'*'*sum(p<x for x in [.05,.01,.001])if p is not None else '','Note 28'])
def panel_a():
 title(1,8,'a','Initial ratings by route and origin')
 a=plot(78,39,158,84)
 tbl=load('review_s6a').set_index('group')
 labels=['A, hub','A, non-hub','O, hub','O, non-hub','D control']
 for y,(tag,name)in enumerate(zip(tbl.index,labels)):
  row=tbl.loc[tag]
  left=0
  for j,(v,col,state)in enumerate([(row.both_separate,teal,'Both separate'),(row.split,split,'Split'),(row.neither,purple,'Both same or related')]):
   q=v/row.n*100
   a.barh(y,q,left=left,height=.64,color=col,edgecolor='white',linewidth=.42)
   if v:a.text(left+q/2,y,str(int(v)),size=7.5,fontweight='bold',color='white'if j!=1 else ink,ha='center',va='center')
   emit('S6a',name,state,row.n,v,'people','review_s6a','group = '+tag)
   left+=q
  assert abs(left-100)<1e-10
 for x,n,col in [(22,'Both separate',teal),(91,'Split',split),(128,'Both same or related',purple)]:
  fig.add_artist(Line2D([x/W],[1-26/H],marker='s',markersize=5,markeredgewidth=0,markerfacecolor=col,transform=fig.transFigure))
  txt(x+6,26,n,sz=7.5)
 a.set_ylim(4.52,-.52);a.set_yticks(range(5),labels);a.set_xticks(np.arange(0,101,25));a.set_xlim(0,100);a.set_xlabel('Share of cases (%)',labelpad=3)
def forest(a,labels,axis):
 a.set_yticks(range(len(labels)),labels);a.set_ylim(len(labels)-.5,-.5)
 a.set_xlim(*axis[:2]);a.set_xticks(axis[2]);a.grid(axis='x',color=grid,linewidth=.52)
 if axis[0]<=0:a.axvline(0,color=muted,linestyle=(0,(3,2)),linewidth=.7)
 for i in range(len(labels)-1):
  a.axhline(i+.5,color=grid,lw=.36)
 a.set_xlabel('A, hub minus other origins (pp)',labelpad=3)
def row(ax,ind,x,lo,hi,j,star=False):
 color=[blue,orange][j]
 yy=ind+[ -.155,.155][j]
 ax.errorbar(x,yy,xerr=[[x-lo],[hi-x]],fmt=['o','s'][j],ms=4.1,capsize=1.85,capthick=.8,linewidth=1.02,color=color,markerfacecolor='white' if j else color,markeredgewidth=.92,clip_on=False,zorder=3)
 if star:ax.annotate(star,(hi,yy),xytext=(2.4,-1.35),textcoords='offset points',fontsize=8,fontweight='bold',color=color,va='center')
def panel_b():
 title(255,8,'b','Calibration restricted to A candidates')
 legend(329,26)
 a=plot(336,39,156,84)
 labels=['Automated only','Calibrated','With count','With count and size'];forest(a,labels,(-1.5,18.2,[0,4,8,12,16]))
 t=load('planned').set_index('procedure');org=load('automatic_C3').set_index('id');s=load('supply').query("uncertainty=='country_plus_review'").set_index(['procedure','controls'])
 for i,l in enumerate(labels):
  for j,(id,method,reader)in enumerate([('program','Program','reader1'),('model','Language model','reader2')]):
   if i==0:
    z=org.loc['address.C3.'+id+'.a.main'];v=z.value;src='automatic_C3';ci='Wild cluster';ref=id;p=z.p
   elif i==1:
    z=t.loc[reader];v=z.estimate;src='planned';ci='Calibration, 20000 draws';ref=reader;p=None
   else:
    control=['ln','ln+ls'][i-2]
    z=s.loc[(reader,control)];v=z.calibrated;src='supply';ci='Calibration, 100000 draws';ref=reader+', '+control;p=None
   row(a,i,v,z.lo,z.hi,j,False if p is None else '*'*sum(p<x for x in [.05,.01,.001]))
   emit('S6b',l,method,10258,v,'pp',src,ref,ci,z.lo,z.hi,p)

def panel_c():
 title(1,175,'c','Sensitivity to disagreement')
 legend(73,193)
 a=plot(78,206,158,88)
 lbl=['Both required','First rater','Second rater','Either sufficient']
 forest(a,lbl,(0,16,[0,4,8,12,16]));t=load('rater_sensitivity').set_index(['procedure','scenario'])
 for i,mode in enumerate(['unanimous','first_person','second_person','at_least_one']):
  for j,(r,name)in enumerate([('reader1','Program'),('reader2','Language model')]):
   z=t.loc[(r,mode)];row(a,i,z.estimate,z.lo,z.hi,j);emit('S6c',lbl[i],name,10258,z.estimate,'pp','rater_sensitivity',r+', '+mode,'Calibration, 100000 draws',z.lo,z.hi)
def panel_d():
 title(255,175,'d','O reassignment before supply adjustment')
 legend(329,193)
 a=plot(307,206,182,88);a.spines['left'].set_visible(True);a.tick_params(axis='y',length=2.5)
 s=load('sensitivity_O').query('hub_rate_pct==0').set_index('procedure')
 o=load('reverse_limits').query("origin=='other' and scenario=='all_O'").pp.iloc[0]
 a.axhline(0,color=muted,lw=.75,dashes=(3,2));a.grid(axis='y',linewidth=.46,color=grid)
 for j,(tag,method,color) in enumerate([('reader1','Program',blue),('reader2','Language model',orange)]):
  u=s.loc[tag];q=u.nonhub_zero_pct
  for rate in [0,10,20,q,30,40]:
   y=u.both_same_rate_gap-rate/100*o
   emit('S6d','Reclassify non-hub O','%s'%method,10258,0 if rate==q else y,'pp','sensitivity_O',tag+', hub rate = 0%')
   entries[-1].append(rate)
  assert abs(u.both_same_rate_gap-o*q/100)<1e-6
  a.plot([0,40],[u.both_same_rate_gap,u.both_same_rate_gap-o*.40],color=color,lw=1.25,zorder=4)
  a.plot(q,0,['o','s'][j],ms=4.2,color=color,markerfacecolor='white' if j else color,zorder=5)
  a.annotate(f'{q:.1f}%',(q,0),xytext=((-24,-12),(5,12))[j],ha='center' if j==0 else 'left',va='center',color=color,weight='bold',size=7.8,textcoords='offset points',arrowprops=dict(arrowstyle='-',color=color,lw=.65,shrinkA=1.5,shrinkB=3.1))
 a.set_xlim(0,40);a.set_xticks(range(0,41,10));a.set_ylim(-5.5,12);a.set_yticks([-4,0,4,8,12]);a.set_ylabel('Unadjusted gap (pp)',labelpad=2)
 a.set_xlabel('Non-hub O reclassified as A (%)',labelpad=3)
if __name__=='__main__':
 panel_a();panel_b();panel_c();panel_d()
 df=pd.DataFrame(entries,columns=['Panel','Measure','Group or specification','Rule','People','Estimate','Lower','Upper','Unit','Interval or bounds','Aggregate source','Record or column','Null','P (two-sided)','Stars','Test ID','Non-hub O to A (%)'])
 assert len(df)==43 and (df.Stars=='***').sum()==2
 df.to_csv(D/'FigS6.csv',index=False,encoding='utf-8-sig',float_format='%.14g')
 tgt=D/'FigS6.pdf'
 fig.savefig(tgt,metadata={'Author':None,'Creator':None,'CreationDate':None,'ModDate':None})
 fig.savefig(D/'FigS6.png',dpi=600)
 with fitz.open(tgt)as z:
  page=z[0];fontlist=sorted({t[3].split('+')[-1]for t in page.get_fonts(full=True)})
  assert fontlist==['Arial-BoldMT','ArialMT'] and not page.get_images()
  page.get_pixmap(dpi=162).save(D/'preview.png')
  assert len(page.get_drawings())>40
  print(fontlist,'display',len(df),'rows')
