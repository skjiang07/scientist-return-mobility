"""Key estimands, outcome families and support summaries for the results review."""
from stats33 import *
def build():
    w=readtable("wild");v=readtable("departure_wild")
    k=["Au","A","O","local"]
    q=w[w.spec.isin(["reference","one_reference","later"]) & w.outcome.isin(k)].copy()
    q["pool"]=q.spec;q["sample"]="located"
    z=v[(v.controls=="base")&v.outcome.isin(k)].copy();z["sample"]="per_departure"
    f=add_holm(pd.concat([q,z],ignore_index=True)[["sample","pool","outcome","n","value","lo","hi","p"]],
         ["sample","pool"])
    agg("four_endpoints",f)
    p=readtable("primary_contrasts")
    choice=readtable("nested_stage")
    rr=readtable("random_profile")
    rows=[]
    def line(focus,units,x,table,est):
        rows.append(dict(question=focus,units=units,sample=x.get("n",""),estimate=x.value,
            low95=x.lo,high95=x.hi,p=x.p,method=est,source_table=table))
    for name,cohort,comparison in [("Au 本人相对基础模型","t57","true_vs_base"),
           ("Au 可替换者本人相对基础模型","t57_peer","true_vs_base"),
           ("Au 本人相对同行平均模型","t57_peer","true_vs_expected"),
           ("Au 在同行平均上加本人","t57_peer","true_over_expected"),("Au 放宽共同支持后在同行平均上加本人","all_peer","true_over_expected")]:
        x=p[(p.metric=="log")&(p.weighting=="people")&(p.target=="Au")&(p.spec==cohort)&(p.comparison==comparison)].iloc[0]
        line(name,"每千人对数损失改善",x,"primary_contrasts","jackknife")
    line("Au 本人对随机同行","每千人对数损失改善",rr.query("metric=='log' and comparison=='true_vs_random' and weighting=='people'").iloc[0],"random_profile","jackknife")
    for tag,group,nm in [("located","reference","十年可定位回流者"),("per_departure","main","十年可比出国者"),
            ("per_departure","five","早期五年可比出国者"),("per_departure","later","晚期五年可比出国者")]:
        for _,x in f[(f["sample"]==tag)&(f.pool==group)].iterrows():
            line(nm+" "+x.outcome,"百分点",x,"four_endpoints","wild")
    for key,main in [("home","原地区与其他地区"),("region","国内具体地区"),("organization","给定地区的机构组"),("joint","联合去向")]:
        t=choice.query("mode=='pre' and spec=='main' and group=='all' and stage==@key").iloc[0]
        line(main,"每千人对数损失改善",t,"nested_stage","jackknife")
    q=readtable("nested_contrast")
    for mode,run,lab in [("pre","main","主样本"),("wide","main","允许未达门槛的机构"),
          ("extended","main","延长联系排除期"),("pre","time","跨期复查")]:
        x=q.query("mode==@mode and spec==@run and group=='all' and left=='organization' and right=='region' and scale=='per1000'").iloc[0]
        line(lab+" 机构改善减地区改善","每千人对数损失改善之差",x,"nested_contrast","jackknife")
    t=readtable("timed_wild")
    for key,lab in [("hit_at_confirm","基准后或之前新识别联系"),("clear_at_confirm","排除回流前新识别联系")]:
        x=t.query("sample=='t57' and outcome==@key").iloc[0]
        line("Au "+lab,"百分点",x,"timed_wild","wild")
    v=readtable("diversity")
    for key,lab in [("reg_eff","地区有效主题数翻倍"),("reg_width","各机构平均专业广度翻倍"),("reg_div","机构组合差异增加0.1")]:
        for endpoint in ["A","local"]:
            x=v.query("sample=='returnees' and FE=='country_field_period' and adjustment=='scale' and measure==@key and outcome==@endpoint").iloc[0]
            line(lab+" "+endpoint,"百分点",x,"diversity","jackknife")
    agg("key_estimates",rows)
    d=pop("analysis")
    rows=[]
    for sample,b in [("t57",balanced(frame())),("t57_peer",selected(balanced(frame()),balanced(frame()).nd_peer.gt(0))),
      ("full",unit(frame())),("departure",balanced(d,restriction=d.main&d.profiled.eq(1))),
      ("later",balanced(frame("later"))),("later_departure",balanced(d,restriction=(~d.main)&d.profiled.eq(1)))]:
        for var in ["all","dom","period","h0"]:
            group=pd.Series("all",index=b.index) if var=="all" else remap(b,var)
            if sample.startswith("later") and var=="period":group[:]="2015-2019"
            for label,inds in b.groupby(group).groups.items():
                u=b.loc[inds]
                vals={y:int(u[y].sum()) for y in ["Au","O","A","Al","D","local","confirmed","ambiguous"]}
                rows.append(dict(sample=sample,group=var,level=label,**standard_stats(u),T_n=int(u["T"].sum()),
                                 **vals))
    agg("cells_and_events",rows)
if __name__=="__main__":build()
