"""Separate author diagnostic of attainable gaps. No manuscript figures are written."""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT/"current/aggregate"
OUT = ROOT/"outputs/diagnostics"
OUT.mkdir(exist_ok=True,parents=True)
for weight in ["normal","bold"]:
    font_manager.findfont(font_manager.FontProperties(family="Arial",weight=weight),
                          fallback_to_default=False)
mpl.rcParams.update({"font.family":"Arial","pdf.fonttype":42,"ps.fonttype":42,
                     "font.size":9.5,"svg.fonttype":"none"})


def read(file,**filters):
    with (DATA/(file+".csv")).open(encoding="utf-8-sig",newline="") as f:
        return [r for r in csv.DictReader(f) if all(r[k]==v for k,v in filters.items())]


def label(x,y,t,size=9,c=None,bold=False,ha="left"):
    ax.text(x,y,t,color=c or ink,fontsize=size,fontweight="bold" if bold else "normal",
            ha=ha,va="center")


def line(x1,y1,x2,y2,c,lw=1,dashes=None):
    p, = ax.plot([x1,x2],[y1,y2],lw=lw,color=c,solid_capstyle="butt")
    if dashes:
        p.set_dashes(dashes)


ink,muted,grid="#132C3B","#405869","#DDE5E9"
navy,blue,ochre="#194D70","#217F8A","#A94B1C"
fig=plt.figure(figsize=(625/72,346/72),facecolor="white")
ax=fig.add_axes([0,0,1,1])
ax.set(xlim=(0,625),ylim=(346,0))
ax.axis("off")
gaps=read("panel_c_limits",balance="field")
assert len(gaps)==2 and [v["rule"] for v in gaps]==["Fh","Fb"]
obs=float(gaps[0]["observed_gap_pp"])
assert all(abs(float(r["observed_gap_pp"])-obs)<1.e-8 for r in gaps)
label(17,19,"How much can the local return gap vary?",14,ink,True)
label(17,38,"Figure 2c diagnostic    /    2,227 returnees    /    13 countries    /    Same people and weights",9,muted)
line(17,52,608,52,grid)
label(17,68,"a",12,ink,True)
label(34,68,"Hub minus other origins",10,ink,True)
label(608,68,"Percentage points",9,muted,False,"right")
x=lambda t:180+(t+5)*13.62
for k in [-5,0,5,10,15,20,25]:
    line(x(k),89,x(k),178,grid if k else "#80929E",.68 if k else 1,dashes=(2,2) if not k else None)
    label(x(k),189,str(k).replace("-","−"),8.8,muted,False,"center")
line(x(obs),88,x(obs),179,ochre,1.1,(3,2))
for row,y,name in zip(gaps,[110,159],["Without supply bands","With supply bands"]):
    lo,hi,exp=[float(row[k]) for k in ("min_gap_pp","max_gap_pp","expected_gap_pp")]
    label(34,y,name,9.2,ink,name.startswith("With "))
    line(x(lo),y,x(hi),y,"#9FC2CB",5.5)
    for val in (lo,hi):
        line(x(val),y-5,x(val),y+5,navy,1.2)
        label(x(val),y-13,f"{val:+.2f}".replace("-","−"),8.7,navy,False,"center")
    ax.scatter(x(exp),y,s=34,edgecolor=navy,facecolor="white",linewidth=1.4,zorder=4)
    label(x(exp)-4,y+12,f"+{exp:.2f}",9,navy,True,"right")
    ax.scatter(x(obs),y,s=33,color=ochre,marker="D",edgecolor="white",linewidth=.5,zorder=4)
    label(x(obs)+4,y+12,f"+{obs:.2f}",9,ochre,True)
line(34,210,49,210,"#9FC2CB",5.5)
label(56,210,"Minimum to maximum over permitted assignments",8.7,muted)
ax.scatter(302,210,s=31,edgecolor=navy,facecolor="white",linewidth=1.3)
label(311,210,"Exchange expectation",8.7,navy)
ax.scatter(437,210,s=25,color=ochre,marker="D")
label(446,210,"Observed gap",8.7,ochre)
line(17,227,608,227,grid)
label(17,244,"b",12,ink,True)
label(34,244,"Where can the local return count change after applying supply bands?",10,ink,True)
summary,=read("panel_c_joint",balance="field",measure="count_after")
names=["Both sides","Hub origins only","Other origins only","Neither side"]
vals=[int(summary[k])for k in ["both","hub_only","other_only","neither"]]
assert sum(vals)==int(summary["strata"])==122
colors=[navy,blue,"#A16932","#DDE5E9"]
left=34
for n,fc in zip(vals,colors):
    width=553*n/sum(vals)
    ax.add_patch(Rectangle((left,260),width,21,color=fc,linewidth=0))
    label(left+width/2,270.5,str(n),9.6,ink if n==vals[-1] else "white",True,"center")
    left+=width
for start,name,c in zip([34,148,285,440],names,colors):
    ax.add_patch(Rectangle((start,295),8,8,color=c,linewidth=0))
    label(start+13,299,name,8.9,muted)
label(34,326,"Strata combine country, period and field. Supply bands group people by local institution count and size.",8.35,muted)
fig.savefig(OUT/"feasible_gap.pdf",metadata={"Creator":"Author diagnostic","CreationDate":None,"ModDate":None})
fig.savefig(OUT/"feasible_gap.png",dpi=240)
plt.close(fig)
