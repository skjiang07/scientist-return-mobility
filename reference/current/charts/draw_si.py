"""Supplementary figures from aggregate results. Run after draw_main.py or separately."""
from draw_main import *
def marks(x,y):
    for j,offset in enumerate([0,73,136]):key(x+offset,y,INK,LABEL[j],'osD'[j],j>0,4.2)
def FigS1():
    start(398)
    specs=[('a','Regional return after excluding O','C1',A,'Regional excess (pp)'),
           ('b','Local return through another institution','C3',H,'A, hub minus other (pp)'),
           ('c','Timing contrast','C2',S,'Difference in changes (pp)'),
           ('d','Hub contrast','C3',H,'A, hub minus other (pp)')]
    t1=['Main sample','2015–2019','Five years','Through 2009']
    t2=['Main interval','Webb weights','Jackknife t','Omit one\ncountry']
    for i,(abc,h,code,col,label) in enumerate(specs):
        x=2+(i%2)*254;y=9+int(i//2)*203
        head(x,y,abc,h);marks(x+45,y+19)
        ax=axat(x+72,y+30,161,125)
        flat(ax,(-1.5,20),[0,5,10,15,20],(-.57,3.57),t1 if i<2 else t2,label,0)
        for k in range(4):
            for j in range(3):
                if i<2:
                    src='narrower_comparisons' if k==3 else 'main_comparisons'
                    r=rec(src,code+'.'+['main','second','five_years','by2009'][k],j)
                    cols=['value','lo','hi']
                else:
                    r=mainrow(code+'.main',j)
                    cols=['value']+list([('lo','hi'),('webb_lo','webb_hi'),('jack_lo','jack_hi'),('loo_min','loo_max')][k])
                assert -1.5<=r[cols[1]] and r[cols[2]]<=20,(code,cols,r[cols[1]],r[cols[2]])
                ci(ax,3-k+.235-.235*j,r,col,'osD'[j],j>0,cols,4.1)
        if i>=2:ax.axhline(.5,lw=.6,c=HAIR,dashes=(3,3))
    out('FigS1')
def FigS2():
    start(372)
    labels=['Program','AI model','Revised,\ngroup','Revised,\nnames only']
    head(2,9,'a','Classification of printed addresses')
    head(258,9,'b','Cases classified as different')
    head(2,202,'c','Names in addresses on route O')
    head(258,202,'d','Estimates after reclassification')
    for c,x,lab in zip([O,D,A],[41,97,180],['Same','Unreadable','Different']):key(x,30,c,lab,'s',sz=5)
    key(303,30,H,'Main sample');key(394,30,H,'2015–2019',hollow=True)
    a=axat(71,43,164,111);flat(a,(0,100),[0,25,50,75,100],(-.55,3.55),labels,'Share of A cases (%)')
    b=axat(330,43,156,111);flat(b,(0,18),[0,5,10,15],(-.55,3.55),labels,'A, hub minus other (pp)',0)
    for j,kind in enumerate(['program','model','corrected','corrected_names']):
        y=3-j;r=diag('printed_address_readings',sample='main',group='all',reader=kind)
        left=0
        for k,col in zip(('same','not_readable','different'),(O,D,A)):
            pct=r['share_'+k]
            a.barh(y,pct,left=left,height=.63,fc=col,edgecolor='white',lw=.55,zorder=2)
            if pct>=5:a.text(left+pct*.5,y,f'{pct:.0f}',color='white',va='center',ha='center',fontsize=7.3)
            left+=pct
        for t,name in enumerate(['main','second']):
            v=rec('printed_addresses',f'address.C3.{kind}.a.{name}')
            ci(b,y+.15-.3*t,v,H,'o',t==1,sz=4.5)
    c=axat(50,230,183,110);t=dat('former_institution_in_address')
    c.bar(t.years,t.named_percent,width=.67,color=O,zorder=3)
    c.set_xticks(range(2,11));c.set_xlim(1.35,10.65);c.set_ylim(0,100)
    c.set_yticks([0,25,50,75,100]);c.grid(axis='y',color=GRID,lw=.5)
    c.set_xlabel('Years after baseline');c.set_ylabel('Address names former\ninstitution or group (%)')
    d=axat(340,230,146,110)
    flat(d,(0,16),[0,5,10,15],(-.55,5.55),['Region, group','Region, program','Region, AI','Time, group','Time, program','Time, AI'],'Contrast (pp)',0)
    d.axhline(2.5,c=GRID,lw=.6)
    for j,(code,c,end) in enumerate([('C1',A,'.main'),('C2',S,'')]):
        ci(d,5-3*j,mainrow(code+'.main',1),c,'s',True,sz=4.25)
        for z,reader in enumerate(['program','model']):
            r=rec('printed_addresses',f'address.{code}.{reader}.a{end}',1)
            ci(d,4-3*j-z,r,c,'o',False,sz=4.5)
    out('FigS2')
def FigS3():
    start(325)
    head(2,9,'a','Regional excess under tighter restrictions')
    key(114,30,A,'Restricted exchange');key(233,30,D,'Main exchange, same people',hollow=True)
    txt(484,30,'n',7.8,'right',True,MUTE)
    a=axat(135,42,299,115)
    flat(a,(0,20),[0,5,10,15,20],(-.5,4.5),['Similar areas','Prior links barred','Both','Both, repeated destination','Both, factor-of-two bands'],'Excess after excluding O (pp)',0)
    for j,tag in enumerate(['supply','noties','noties_supply','noties_supply_both','octave']):
        for z,scope in enumerate(['restricted','plain']):
            r=rec('narrower_comparisons',f'nestpre.{tag}.{scope}')
            ci(a,4-j+.145-.29*z,r,D if z else A,'o',bool(z),sz=4.55)
            if z==0:txt(484,42+(j+.5)*23,f'{int(r.n):,}',7.8,'right')
    head(2,205,'b','Bounds for unresolved return regions')
    for j,k in enumerate(['Unrestricted','Record-compatible']):
        x=102+j*105;segment(x,226,x+14,226,'#CCD5DC' if j==0 else MUTE,5)
        txt(x+19,226,k,7.55)
    key(345,226,S,'Known only',hollow=True)
    b=axat(135,238,299,55)
    flat(b,(-22,26),[-20,-10,0,10,20],(-.5,1.5),['A, hub minus other','Regional share,\nlater minus early'],'Possible range (pp)',0)
    v=dat('unknown_regions')
    for j,(tag,color) in enumerate([('route A, hub',H),('change in regional',A)]):
        for z,k in enumerate(['miss','possible']):
            r=v[v.quantity.str.startswith(tag) & v.rule.eq(k)].iloc[0]
            b.plot([r.lower,r.upper],[1-j]*2,c=color,lw=7,alpha=.25 if not z else 1,solid_capstyle='butt',zorder=2)
        b.plot(r.known_only,1-j,'o',ms=5.5,mfc='white',mec=S,mew=1.1,zorder=3)
    out('FigS3')

def OriginComparisons():
    start(538)
    df=dat('domain_period_country').query("rule=='O'")
    countries=sorted(df[df['by']=='orig'].label.unique())
    assert len(countries)==25
    specs=[('C1','Regional excess',A),('C2','Timing contrast',S),('C3','A, hub minus other',H)]
    head(2,9,'a','Origin countries')
    key(192,9,S,'Estimate');txt(258,9,'–   No eligible cell',7.6);txt(363,9,'n   Returnees in comparison',7.6)
    head(2,394,'b','Domains and baseline periods')
    for j,(code,lab,col) in enumerate(specs):
        x=93+j*143
        txt(x+41,30,lab,8.05,'center',True,col);txt(x+108,30,'n',7.7,'right',True,MUTE)
        a=axat(x,40,86,312)
        flat(a,(-18,34),[-15,0,15,30],(-.5,24.5),countries if j==0 else None,'Estimate (pp)',0)
        for k,country in enumerate(countries):
            r=df[(df['by']=='orig')&(df.label==country)&(df.comparison==code)]
            y=24-k
            if k%2==0:a.axhspan(y-.5,y+.5,ec='none',fc='#F4F7F8',zorder=-2)
            if len(r):
                r=r.iloc[0]
                a.plot([0,r.est],[y,y],color=col,lw=.7,alpha=.5)
                a.plot(r.est,y,'o',ms=4.6,mfc=col,mec='white',mew=.45)
                p=f'{int(r.N):,}'
            else:p='–'
            txt(x+109,40+(k+.5)/25*312,p,7.45,'right',False,MUTE)
        txt(x+41,411,lab,8.05,'center',True,col)
        v=axat(x,421,110,85)
        order=['Health Sciences','Life Sciences','Physical Sciences','Social Sciences','0','1','2']
        labels=['Health sciences','Life sciences','Physical sciences','Social sciences','1998–2004','2005–2011','2012–2014']
        flat(v,(-5,33),[0,10,20,30],(-.55,6.55),labels if not j else None,'Estimate (pp)',0)
        v.axhline(2.5,color=HAIR,lw=.75)
        for index,t in enumerate(order):
            r=diag('domain_period_country',rule='O',comparison=code,by='dom' if index<4 else 'period',label=t)
            if np.isnan(r.lower):
                v.plot(r.est,6-index,'x',color=col,ms=4.6,mew=1.1)
            else:ci(v,6-index,r,col,'o',False,WB,4.2)
    out('OriginComparisons')
if __name__=='__main__':
    for fn in (FigS1,FigS2,FigS3,OriginComparisons):
        if not sys.argv[1:] or fn.__name__ in sys.argv[1:]:fn()
