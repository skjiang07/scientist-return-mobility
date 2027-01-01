"""Draw Figures 1, 3 and 4 and Supplementary Figure 5 from aggregate inputs."""
from pathlib import Path
from functools import lru_cache
import sys
import numpy as np
from inference import match
import json
audit=[]
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator
ROOT=Path(__file__).resolve().parent
DEST=ROOT/'output'
DEST.mkdir(exist_ok=True)
for face in ('',' Bold',' Italic'):
    font_file=Path('/System/Library/Fonts/Supplemental/Arial'+face+'.ttf')
    if font_file.exists():font_manager.fontManager.addfont(str(font_file))
font_manager.findfont('Arial' ,fallback_to_default=False)
mpl.rcParams.update({'font.family':'Arial','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'axes.labelpad':2.5,
'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':0.55,'xtick.major.width':0.55,
'ytick.major.width':0.55,'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.pad':2.5,'ytick.major.pad':2.5,
'axes.axisbelow':True,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
'xtick.labelsize':7.6,'ytick.labelsize':8,'legend.fontsize':7.6,'legend.frameon':False,'axes.unicode_minus':True})
W=178/25.4*72
INK='#17252D';MUTE='#4E606B';HAIR='#B8C4CC';GRID='#E2E7E9';S='#243844'
O,A,D,U='#246FAB','#BB571C','#617787','#85549B'
H,B='#087E70','#8455A3'
FAINT=['#D6E8F5','#F9E2CD','#E8EDF0']
RULE=['identifier','group','site']; LABEL=['Identifier','Group','Site']
mpl.rcParams.update({'text.color':INK,'axes.edgecolor':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK})
@lru_cache(None)
def dat(n):return pd.read_csv(ROOT/'data'/(n+'.csv'))
def diag(n,**kwargs):
    x=dat(n)
    for a,b in kwargs.items():x=x[x[a].eq(b)]
    assert len(x)==1,(n,kwargs,len(x))
    r=x.iloc[0];r.attrs['source']=n
    return r
def rec(n,key,r=0):return diag(n,id=key,rule=RULE[r])
def mainrow(key,r=0):return rec('main_comparisons',key,r)
def start(h):
    global fig,Y
    audit.clear()
    Y=h
    fig=plt.figure(figsize=(W/72,Y/72),dpi=144,facecolor='white')
    return fig
def axat(x,y,w,h):return fig.add_axes([x/W,1-(y+h)/Y,w/W,h/Y])
def txt(x,y,s,sz=8,ha='left',bold=False,c=INK,**kw):return fig.text(x/W,1-y/Y,s,fontsize=sz,ha=ha,va='center',weight='bold' if bold else 'normal',color=c,**kw)
def segment(x1,y1,x2,y2,c=HAIR,lw=.55,**kw):
    fig.add_artist(Line2D([x1/W,x2/W],[1-y1/Y,1-y2/Y],color=c,lw=lw,transform=fig.transFigure,**kw))
def dot(x,y,c,m='o',hollow=False,sz=4.4):
    fig.add_artist(Line2D([x/W],[1-y/Y],marker=m,ms=sz,mfc='white' if hollow else c,mec=c,mew=1 if hollow else .55,linestyle='none',transform=fig.transFigure))
def key(x,y,c,s,m='o',hollow=False,sz=4.5):
    dot(x,y,c,m,hollow,sz);txt(x+6,y,s,7.6)
def head(x,y,a,title):
    txt(x,y-.7,a,11,'left',True,'#101516');txt(x+14,y,title,8.8,'left',True)
def flat(ax,xlim,ticks,ylim,labs=None,lab=None,ref=None):
    ax.set_xlim(*xlim);ax.set_xticks(ticks)
    ax.spines['left'].set_visible(False);ax.grid(axis='x',lw=.5,color=GRID)
    ax.tick_params(axis='y',length=0,pad=5)
    if labs:ax.set_yticks(np.arange(len(labs))[::-1],labels=labs)
    else:ax.set_yticks([])
    ax.set_ylim(*ylim)
    if lab:ax.set_xlabel(lab)
    if ref is not None:ax.axvline(ref,lw=.8,color='#617580',ls=(0,(3,2)),zorder=1)
def pair(ax,y,x0,x1,c,m='o',number=False):
    ax.plot([x0,x1],[y,y],color=c,lw=1.3,zorder=2)
    for a,h in ((x0,True),(x1,False)):
        ax.plot(a,y,m,ms=5,mec=c,mew=1,mfc='white' if h else c,zorder=3)
        if number:ax.annotate(f'{a:.2f}',(a,y),xytext=(0,5.0),textcoords='offset points',ha='center',va='bottom',fontsize=7.7)
def flag(row,cols=('value','lo','hi')):
    if cols[1]=='loo_min':return ''
    how={'webb_lo':'webb','jack_lo':'jack'}.get(cols[1])
    z=match(row.attrs['source'],row.name,how)
    assert z.flag=='agrees',(row.name,z)
    np.testing.assert_allclose([row[k]for k in cols],[z.estimate,z.lower,z.upper],atol=1.e-6)
    audit.append([z.code,z.stars])
    return z.stars
def ci(ax,y,row,c,m='o',open_=False,cols=('value','lo','hi'),sz=4.8,lab=None):
    x,l,r=[row[q] for q in cols]
    assert (l<=x<=r or np.isnan(l))
    ax.errorbar(x,y,xerr=[[x-l],[r-x]],fmt=m,ms=sz,mec=c,mfc='white' if open_ else c,mew=.95,lw=1.04,ecolor=c,capsize=2.25,zorder=4,clip_on=False)
    symbol=flag(row,cols)
    if symbol and lab is None:
        # Labels are adjacent to the whisker and share its row. Stars never encode effect size.
        to_right=x>0
        ax.annotate(symbol,(r if to_right else l,y),xytext=(3.1 if to_right else -3.1,-1.9),textcoords='offset points',ha='left' if to_right else 'right',va='center',fontsize=8.7,fontweight='bold',color=c,annotation_clip=False,clip_on=False)
    if lab is not None:ax.annotate(lab+symbol,(x,y),xytext=(0,5.25),textcoords='offset points',ha='center',va='bottom',fontsize=7.9)
def out(name):
    (DEST/'audit').mkdir(parents=True,exist_ok=True)
    (DEST/'audit'/(name+'.json')).write_text(json.dumps(audit,indent=1)+'\n')
    fig.canvas.draw()
    bounds=fig.bbox
    for tx in fig.findobj(mpl.text.Text):
        if not tx.get_visible() or not tx.get_text():continue
        b=tx.get_window_extent()
        if b.x0<bounds.x0-1 or b.x1>bounds.x1+1 or b.y0<bounds.y0-1 or b.y1>bounds.y1+1:
            print('Check bounds:',name,tx.get_text(),np.array(b.extents)/2)
    fig.savefig(DEST/(name+'.pdf'),metadata=dict(Creator=None,Producer=None,CreationDate=None))
    fig.savefig(DEST/(name+'.png'),dpi=600)
    plt.close(fig)
    print('Saved',name)
WB=('mid','lower','upper')
def HubComparisons():
    start(306)
    head(2,9,'a','Another local institution (A)')
    head(221,9,'b','Absolute excess')
    head(368,9,'c','Relative return')
    key(56,25,S,'Observed');key(119,25,S,'Expected',hollow=True)
    a=axat(53,34,145,66);flat(a,(0,22),[0,5,10,15,20],(-.46,1.69),['Hub','Other'],'Share of returnees (%)')
    b=axat(233,34,112,66);flat(b,(0,12),[0,3,6,9,12],(-.46,1.69),lab='Observed − expected (pp)',ref=0)
    c=axat(380,34,113,66);flat(c,(0,6),[0,1,2,3,4,5,6],(-.46,1.69),lab='Observed / expected',ref=1)
    for name,y,col,m in [('hub',1,H,'o'),('nonhub',0,B,'s')]:
        def row(k):return diag('hub_scales_official',rule='O',scenario='official',metric=name+'_'+k)
        pair(a,y,row('expected').value,row('observed').value,col,m,True)
        for ax,k,template in [(b,'excess','+{:.2f}'),(c,'oe','{:.2f}×')]:
            r=row(k);ci(ax,y,r,col,m,lab=template.format(r.value))
    head(2,148,'d','Institutional definition and adjustment')
    head(262,148,'e','Overlap in local institution counts')
    key(14,166,H,'Unadjusted');key(85,166,S,'Count','s',True);key(136,166,'#B55826','Count and size','D')
    txt(319,166,'Sample',7.5,'right',True,MUTE);txt(359,166,'n',7.5,'right',True,MUTE)
    txt(430,166,'Adjusted for count',7.5,'center',True,MUTE)
    d=axat(56,177,182,95);flat(d,(-5,19),[-5,0,5,10,15],(-.55,2.55),LABEL,'A, hub minus other (pp)',ref=0)
    for j in range(3):
        for key1,off,col,m,op in [('none',.235,H,'o',False),('number',0,S,'s',True),('number_size',-.235,'#B55826','D',False)]:
            r=rec('number_of_institutions',f'supply.C3.{key1}.main',j)
            ci(d,2-j+off,r,col,m,op,sz=4.1)
    e=axat(372,177,118,95);flat(e,(-5,12),[-5,0,5,10],(-.55,3.55),lab='A, hub minus other (pp)',ref=0)
    for j,(code,label) in enumerate([('all','All'),('2xN','Broad bands'),('sqrt2xN','Fine bands'),('within_range','Shared range')]):
        r=diag('C3_supply_overlap',rule='O',cut=10,subsample=code,controls='ln')
        yy=177+(j+.55)/4.1*95
        txt(319,yy,label,7.8,'right');txt(359,yy,f'{r.N:,}',7.8,'right')
        ci(e,3-j,r,S,'s',True,('adjusted','low','high'),4.5)
    out('HubComparisons')

def tile(x,y,w,h,fc,edge='none',lw=.5):
    fig.add_artist(Rectangle((x/W,1-(y+h)/Y),w/W,h/Y,facecolor=fc,edgecolor=edge,lw=lw,transform=fig.transFigure,zorder=.4))
def grid_demo(x,y,barred=False):
    # Two illustrative exchanges in a four-destination setting.
    z=19
    txt(x+2*z,y-24,'Return institution',7.7,'center',True)
    txt(x-27,y+2*z,'Former institution',7.7,'center',True,rotation=90)
    for j,k in enumerate('JKLM'):
        xx=x+(j+.5)*z;yy=y+(j+.5)*z
        txt(xx,y-10,k,7.7,'center');txt(x-10,yy,k,7.7,'center')
        for i in range(4):
            q=0 if i==j else (1 if i//2==j//2 else 2)
            tile(x+z*i,y+j*z,z,z,'#FAFBFC' if not q and barred else FAINT[q],'white',.9)
            if not q and barred:
                dot(xx,yy,'#5D6970','x',True,6)
        # Two of the four assignments cross a regional boundary in each example.
        q=((1,2,3,0) if barred else (0,2,1,3))[j]
        dot(x+(q+.5)*z,yy,INK,'o',False,4.3)
    for q in (0,1):
        segment(x+q*2*z+1,y-3,x+(q+1)*2*z-1,y-3,MUTE,.7)
        segment(x-3,y+q*2*z+1,x-3,y+(q+1)*2*z-1,MUTE,.7)
    a=x+96
    for j,(code,t) in enumerate(zip('OAD',['Former institution','Other local institution','Other region'])):
        yy=y+7+j*16
        if j==0 and barred:
            dot(a,yy,'#5D6970','x',True,6);txt(a+9,yy,'Excluded (O)',7.8)
        else:
            tile(a-4,yy-4,8,8,FAINT[j],HAIR);txt(a+9,yy,t+' ('+code+')',7.65)
    key(a,y+57,INK,'One assignment')
    txt(a+9,y+71,('9' if barred else '24')+' possible in total',7.6,c=MUTE)
def Fig1():
    start(443)
    head(2,9,'a','Three routes back to the origin country')
    head(260,9,'b','Unrestricted exchange')
    def route(k,r=0):return rec('routes_and_excess',k+'.main',r)
    txt(14,34,'Regions known at both ends',8,'left',True)
    txt(241,34,f'n = {int(route("route.O").n):,}',8,'right',True)
    segment(14,42,241,42)
    txt(14,68,'Former\nregion',8)
    segment(60,55,60,81,INK,.85)
    for j,(code,c,lab) in enumerate(zip('OAD',[O,A,D],['Former institution','Another institution','Any institution'])):
        y=55+j*26 if j!=2 else 111
        cnt=int(route(f'route.{code}').events)
        if j<2:segment(60,y,72,y,INK,.85)
        else:
            txt(14,y,'Other region',8);segment(14,96,241,96,GRID,.7)
        tile(73,y-8,16,16,c);txt(81,y+.2,code,8,'center',True,'white')
        txt(98,y,lab,8);txt(241,y,f'{cnt:,}',8.2,'right')
    grid_demo(301,45)
    head(2,154,'c','How the institutional definition changes the split')
    head(260,154,'d','Regional excess and its two components')
    key(18,174,O,'Former (O)','s');key(84,174,A,'Other local (A)','s');key(163,174,D,'Elsewhere (D)','s')
    key(307,174,S,'Observed');key(373,174,S,'Expected',hollow=True);txt(498,174,'Excess (pp)',7.6,'right',True,MUTE)
    a=axat(52,185,182,81);flat(a,(0,100),[0,25,50,75,100],(-.55,2.55),LABEL,'Share of returnees (%)')
    for j in range(3):
        startx=0
        for code,c,tint in zip('OAD',(O,A,D),('white','white','white')):
            value=route('route.'+code,j).value
            a.barh(2-j,value,left=startx,height=.65,fc=c,edgecolor='white',lw=.7,zorder=2)
            small=value<8
            a.text(startx+.5*value,2-j+.02,f'{value:.1f}',fontsize=7 if small else 7.7,color=INK if small else tint,va='center',ha='center',fontweight='bold' if small else 'normal',bbox=dict(boxstyle='square,pad=.09',fc='white',ec='none') if small else None)
            startx+=value
    b=axat(340,185,111,81);flat(b,(0,60),[0,20,40,60],(-.55,2.55),['Region (O + A)','Former (O)','Other local (A)'],'Share of returnees (%)')
    for j,(code,c) in enumerate(zip('SOA',(S,O,A))):
        s,t,v=[route(k+'.'+code).value for k in ['exp','obs','excess']]
        pair(b,2-j,s,t,c)
        txt(493,185+(j+.55)*81/3.1,f'+{v:.1f}'+flag(route('excess.'+code)),8,'right',True,c)
    head(2,311,'e','Excess by origin country')
    key(170,311,S,'Former region (O + A)');key(286,311,O,'Former institution (O)','s',True)
    d=dat('excess_by_country').query("rule=='identifier'").sort_values('excess_region',ascending=False)
    e=axat(44,327,450,86);e.set_xlim(-.6,len(d)-.4);e.set_ylim(0,72)
    e.grid(axis='y',color=GRID,lw=.5);e.set_xticks(np.arange(len(d)),labels=d.orig);e.tick_params(axis='x',labelsize=7.5)
    e.set_yticks([0,20,40,60]);e.set_ylabel('Excess (pp)');e.set_xlabel('Origin country')
    for j,r in enumerate(d.itertuples()):
        e.plot([j-.075,j+.075],[r.excess_region,r.excess_old],lw=.95,color=HAIR)
        e.plot(j-.075,r.excess_region,'o',ms=4.4,mec=S,mfc=S,mew=.65)
        e.plot(j+.075,r.excess_old,'s',ms=4.4,mec=O,mfc='white',mew=1.1)
    out('Fig1')

def Fig3():
    start(378)
    head(2,9,'a','First confirmed returns')
    head(258,9,'b','Excess in two return cohorts')
    a=axat(43,52,186,103)
    t=dat('yearly_rates').query("rule=='identifier'").copy()
    assert (t.placed==t.O+t.A+t.D).all()
    t['rate_U']=(t.returned-t.placed)*1000/t.at_risk
    a.set_xlim(1.8,10.2);a.set_ylim(0,17.5);a.set_xticks(range(2,11));a.set_yticks([0,4,8,12,16])
    a.axvline(5.5,ls=(0,(3,3)),color=MUTE,lw=.75)
    a.grid(axis='y',color=GRID,lw=.5);a.set_xlabel('Years after baseline')
    a.set_ylabel('Returns per 1,000 people\nstill at risk')
    for (j,c,m,left,top,label) in [('O',O,'o',34,27,'Former (O)'),('A',A,'s',124,27,'Other local (A)'),
                                  ('D',D,'^',34,41,'Elsewhere (D)'),('U',U,'D',124,41,'Region unresolved')]:
        key(left,top,c,label,m,sz=4)
        a.plot(t.year,t['rate_'+j],marker=m,ms=4.4,ls='--' if j=='U' else '-',lw=1.05,c=c,mfc=c,mec='white',mew=.4)
    b=axat(300,52,186,103)
    b.set_ylim(0,34);b.set_yticks([0,10,20,30]);b.set_xlim(-.5,1.5)
    b.grid(axis='y',color=GRID,lw=.5);b.set_xticks([0,1],labels=['Early (2–5 years)','Later (6–10 years)'])
    b.set_ylabel('Excess (pp)');b.set_xlabel('Time to confirmed return')
    for j,(code,c,lab) in enumerate([('oe',O,'Former institution, all returnees'),('ex',A,'Former region, excluding O')]):
        q=diag('C2_time_contrasts',rule='O',scenario='with_self',metric=code)
        n=int(q.N if j==0 else q.n)
        key(300,27+14*j,c,lab+f' (n = {n:,})','s',sz=5.2)
        for q1,v in enumerate([q['first'],q['last']]):
            x=q1-.18+.36*j
            b.bar(x,v,width=.33,color=c)
            b.text(x,v+1.2,f'{v:.1f}',ha='center',va='bottom',fontsize=7.7,color=c,weight='bold')
    head(2,206,'c','Later minus early by definition')
    head(258,206,'d','Timing contrast under different restrictions')
    for j,(mk,x) in enumerate(zip(('o','s','D'),(30,107,173))):key(x,229,S,LABEL[j],mk,hollow=j>0,sz=4.25)
    c=axat(90,244,145,102)
    flat(c,(-16.8,16.8),[-15,-10,-5,0,5,10,15],(-.6,2.6),['Former\ninstitution','Region,\nexcluding O','Difference\nin changes'],'Change in excess (pp)',ref=0)
    for g,(k,col) in enumerate(zip(['institution','region','main'],[O,A,S])):
        for j,m in enumerate('osD'):
            row=mainrow('C2.'+k,j)
            ci(c,2-g+.23-.23*j,row,col,m,j!=0,sz=4.3)
    d=axat(362,244,127,102)
    labs=['Main comparison','Common pool','No own destination','Same denominator','Omit years 2 and 3']
    flat(d,(-3,20),[0,5,10,15,20],(-.55,4.55),labs,'Difference in changes (pp)',ref=0)
    def cc(k,t='gap'):return diag('C2_time_contrasts',rule='O',scenario=k,metric=t)
    key(320,229,S,'Main');key(385,229,S,'Sensitivity analysis','o',True)
    vv=[mainrow('C2.main'),diag('C2_common_pool',rule='O',test='gap'),cc('without_self'),cc('with_self','same_den'),cc('4to5_6to10')]
    for j,v in enumerate(vv):ci(d,4-j,v,S,'o',j!=0,WB if j else ('value','lo','hi'),4.7)
    out('Fig3')

new=ROOT/'table'
src=ROOT/'source/table'
def star(p):return ''.join('*'for z in [.05,.01,.001]if p<z)
def fmt(v):return f'{v:+.2f}'.replace('-','−')
def select(file,local=False,**kw):
 t=pd.read_csv((new if local else src)/(file+'.csv'))
 for k,v in kw.items():t=t[t[k]==v]
 assert len(t)==1,(file,kw,len(t))
 z=t.iloc[0].copy()
 z['table_name']=file;z['where']=' & '.join(f'{k}={v}'for k,v in kw.items())
 return z
def signed(z,sgn=1,pre=''):
 r=z.copy()
 for k in ['value','lo','hi','p']:r[k]=z[pre+k]
 if sgn==-1:
  r['lo'],r['hi'],r['value']=-r['hi'],-r['lo'],-r['value']
 r['where']+=f" | {pre} sign={sgn}"
 return r
def addci(a,y,r,c,mark='o',open_=False,sz=4.6):
 val=r.value
 a.errorbar(val,y,xerr=[[val-r.lo],[r.hi-val]],fmt=mark,ms=sz,mec=c,mfc='white' if open_ else c,mew=.95,lw=1.04,ecolor=c,capsize=2.1,zorder=4,clip_on=False)
def item(panel,lab,z,N,unit='pp',aux='',adj=''):
 return dict(panel=panel,label=lab,n=N,measure=z.value,lower=z.lo,upper=z.hi,p=z.p,stars=star(z.p),unit=unit,extra=aux,adjustment=adj,source=z.table_name,selection=z['where'])
def Fig4():
 start(490)
 heading='Hub minus non-hub (pp)'
 data=[]
 def row(panel,a,y,i,lab,xlab,xend,z,n,col,shape='o',weight=False,indent=0):
  yy=y+i
  txt(xlab+indent,yy,lab,7.55,'left',weight,INK if not weight else col)
  addci(a,yy,z,col,shape,sz=4.4)
  txt(xend,yy,fmt(z.value)+star(z.p),7.65,'right',weight,col)
  data.append(item(panel,lab.strip(),z,int(n)))
 def axis(x,y,w,h,r,ticks,title):
  v=axat(x,y,w,h);flat(v,r,ticks,(y+h,y),lab=title,ref=0)
  v.tick_params(axis='x',labelsize=7.5)
  return v
 head(2,333,'e','Returns per 100 departures')
 txt(16,350,'62,667 comparable departures',7.75,c=MUTE)
 axa=axis(106,358,96,101,(-4.15,4.15),[-4,-2,0,2,4],heading)
 for j,(k,lab,col) in enumerate([('national','Origin country',S),('S','Former region',H),('D','Another region',D),('D_to_H','To a hub',H),('D_to_U','To a non-hub',B),('missing','Region unresolved',MUTE)]):
  z=select('departure_exact',True,measure=k)
  row('4e',axa,358+101/12,101*j/6,lab,13,249,z,z.n,col,'s'if j in [3,4]else'o',j==0,10 if j in [3,4]else 0)
 head(2,173,'c','Destinations after a change of region')
 txt(16,190,'4,737 returnees to a different region',7.75,c=MUTE)
 rawcounts=select('directions',pool='main',slice='all')
 tile(14,204,6.5,6.5,H);txt(24,207.2,'To a hub',7.75)
 tile(76,204,6.5,6.5,B);txt(86,207.2,'To a non-hub',7.75)
 for i,(k,name)in enumerate([('H','From a hub'),('U','From a non-hub')]):
  y0=226+i*47
  n=rawcounts['D_'+k];a=rawcounts[k+'H'];b=rawcounts[k+'U']
  assert n==a+b
  txt(14,y0,name,8,'left',True)
  txt(238,y0,f'{int(a):,} of {int(n):,} to hubs',7.7,'right',False,MUTE)
  x=14.;w=224.
  for num,col,j in [(a,H,'H'),(b,B,'U')]:
   width=w*num/n
   tile(x,y0+7,width,21,col)
   txt(x+width/2,y0+17.5,f'{100*num/n:.1f}%',8.1,'center',True,'white')
   x+=width
   data.append(dict(panel='4c',label=name+(' to a hub' if j=='H' else ' to a non-hub'),n=int(n),measure=100*num/n,unit='%',extra=int(num),source='directions',selection='main, all, '+k+j))
 head(262,333,'f','Gap in the share going to hubs')
 txt(276,350,'4,529 cross-region returns in comparable groups',7.6,c=MUTE)
 axc=axis(366,358,89,101,(-21,6),[-20,-15,-10,-5,0,5],heading)
 st=select('standard_D',pool='main',by='orig.period.dom',reference='field')
 for j,(pr,lab,col) in enumerate([('difference_obs_','Observed',S),('all_','Origin allowed',MUTE),('difference_ref_','Origin excluded',D),('','Residual gap',H)]):
  r=signed(st,-1,pr)
  row('4f',axc,358+101/8,101*j/4,lab,273,502,r,st.n,col,'s' if j in [1,2]else'o'if j==0 else'D',j in [0,3])
 head(262,173,'d','Contributions to regional concentration')
 txt(276,190,'10,595 returnees with both regions known',7.6,c=MUTE)
 axd=axis(366,199,89,91,(-6.25,4.25),[-6,-4,-2,0,2,4],'Change in co-location (pp)')
 def conc(metric='distinct',pool='main'):
  return select('concentration',pool=pool,scope='all',weight='n',metric=metric)
 for j,(pathcode,lab,col) in enumerate([('UH','Non-hub to hub',H),('HU','Hub to non-hub',B),('HH','Between hubs',H),('UU','Between non-hubs',B),('','Total',S)]):
  total=pathcode=='';r=conc('part_'+pathcode if pathcode else 'distinct')
  row('4d',axd,199+91/10,91*j/5,lab,273,502,r,r.n_obs,col,'D'if total else'o'if j<2 else's',total)
  if not total:
   data[-1]['extra']=int(rawcounts[pathcode])
   txt(359,199+91*(j+.5)/5,f'{int(rawcounts[pathcode]):,}',7.4,'right',False,MUTE)
 head(2,9,'a','Regional concentration in 25 countries')
 axp=axat(52,34,164,102)
 allc=pd.read_csv(src/'concentration_groups.csv').query('by=="orig"').copy()
 assert len(allc)==25 and (allc.distinct_value<0).sum()==18
 axp.set_xlim(0,76);axp.set_ylim(0,76);axp.set_xticks([0,20,40,60]);axp.set_yticks([0,20,40,60]);axp.grid(lw=.47,color=GRID);axp.plot([0,76],[0,76],ls=(0,(3,2)),color=MUTE,lw=.84)
 axp.set_xlabel('Before departure (%)');axp.set_ylabel('On return (%)')
 for t in allc.sort_values('n',ascending=False).itertuples():
  down=t.distinct_value<0
  axp.scatter([t.distinct_before],[t.distinct_after],s=10+t.n*.065,facecolor=H if down else 'white',edgecolor='white' if down else B,marker='o'if down else's',lw=.55 if down else 1.05,alpha=.89,zorder=3)
  # Label the extreme starting probabilities and changes, including a country with an increase.
  if t.level in ['IR','FR','US','NL']:
   dx,dy={'US':(-3,14),'IR':(7,-2),'NL':(-13,13),'FR':(2,-11)}[t.level]
   kw={'arrowprops':dict(arrowstyle='-',lw=.48,color=MUTE,shrinkA=.8,shrinkB=5)} if t.level in ['US','NL'] else {}
   axp.annotate(t.level,(t.distinct_before,t.distinct_after),xytext=(dx,dy),textcoords='offset points',fontsize=7.2,color=MUTE,annotation_clip=False,ha='center' if t.level in ['US','NL']else 'left',**kw)
  data.append(dict(panel='4a',label=t.level,n=t.n,measure=t.distinct_value,unit='pp',before=t.distinct_before,after=t.distinct_after,source='concentration_groups',selection='orig='+t.level))
 key(61,41,B,'Higher (7)','s',True,4.2);key(61,54,H,'Lower (18)','o',False,4.2)
 head(262,9,'b','Change in concentration across samples')
 txt(276,25,'At return minus before departure',7.65,c=MUTE)
 axf=axis(366,33,89,103,(-6.4,1.55),[-6,-4,-2,0],'Change in co-location (pp)')
 def rb(tag):
  a=select('robustness',tag=tag)
  a['n_obs']=a.distinct_n_obs
  return signed(a,1,'distinct_')
 single=select('pathways',True,definition='one-one',rule='identifier',contrast='concentration')
 main=conc()
 txt(16,25,f'Co-location, {main.before:.2f}% before and {main.after:.2f}% on return',7.65,c=MUTE)
 data.append(dict(panel='4a',label='Pooled',n=main.n_obs,measure=main.value,unit='pp',before=main.before,after=main.after,source='concentration',selection='main, all, person-weighted'))
 for j,(r,lab) in enumerate([(main,'Main sample'),(single,'One ID at each end'),(rb('without_IN_JP_KR'),'Omit IN, JP and KR'),(rb('functional_areas'),'Urban areas'),(select('place_concentration',True,pool='main',source='text',tag='core'),'Printed addresses'),(conc(pool='second'),'Later cohort'),(select('job_concentration',True,tag='jobs'),'ORCID jobs'),(select('job_concentration',True,tag='text'),'ORCID place names')]):
  row('4b',axf,33+103/16,103*j/8,lab,273,502,r,r.get('n_obs',r.get('n')),S if not j else D if j<6 else O,'D'if not j else 'o' if j<6 else's',j==0)
 q=pd.DataFrame(data).sort_values('panel',kind='stable').reset_index(drop=True)
 q.to_csv(DEST/'Fig4_source.csv',index=False,float_format='%.12g')
 assert np.isclose(q.query('panel=="4d"').measure.iloc[:-1].sum(),conc().value)
 out('Fig4')

if __name__ == '__main__':
    for fun in (Fig1, Fig3, Fig4, HubComparisons):
        fun()
