"""Condition on both actual destination groups. No model of institution size or popularity."""
from collections import defaultdict
from choice33 import *
def pairs():
    c=Cases()
    pre=pop("pre").groupby("index0").wid.agg(set).to_dict()
    metrics=[];flow=[];local=[]
    for cohort in ["main","later"]:
        for route in ["Au","Du"]:
            for rule in ["all_supported","standard","no_contact","year","domain","field_period","within_origin"]:
                if cohort=="later" and rule not in ["all_supported","standard","no_contact"]:continue
                if rule=="within_origin" and route=="Au":continue
                if rule=="all_supported":
                    z=c.e[c.e.supported&(c.e.route==route)&(c.e.pool==cohort)].reset_index()
                    f=c.f[c.f.index0.isin(z.index0)]
                else:z,f=c.pick(route,cohort,"no_contact" if rule=="no_contact" else "standard")
                matrix=dict(zip(zip(f.index0,f.family),f.ownfit))
                target=z.set_index("index0").target.to_dict()
                first=z.set_index("index0").firstH.to_dict()
                z=z.set_index("index0",drop=False)
                keys=["orig","p1","period","dom" if rule=="domain" else "field"]
                if rule=="within_origin":keys+=["p0"]
                rows=[];degs=defaultdict(int)
                for labels,group in z.groupby(keys):
                    for i,j in itertools.combinations(group.index,2):
                        x=target[i];y=target[j]
                        if x==y or (i,y) not in matrix or (j,x) not in matrix:continue
                        if abs(first[i]-first[j])>dict(year=0,field_period=10).get(rule,3):continue
                        if not pre[i].isdisjoint(pre[j]):continue
                        a,b=matrix[i,x],matrix[j,y]
                        u,v=matrix[i,y],matrix[j,x]
                        delta=50*(a+b-u-v)
                        degs[i]+=1;degs[j]+=1
                        rows.append(dict(orig=labels[0],id1=i,id2=j,observed=50*(a+b),swapped=50*(u+v),
                                    delta=delta,any_delta=50*(int(a>0)+int(b>0)-int(u>0)-int(v>0)),
                                    better=float(delta>1.e-8),worse=float(delta< -1.e-8),ties=float(abs(delta)<=1.e-8)))
                q=pd.DataFrame(rows)
                inf=dict(cohort=cohort,route=route,rule=rule,eligible=len(z),n=len(degs),pairs=len(rows),
                        countries=q.orig.nunique() if len(q)>0 else 0)
                flow.append(inf)
                if len(degs)<30 or inf["countries"]<6:continue
                w=.5/q.id1.map(degs)+.5/q.id2.map(degs)
                align(w.sum(),len(degs)/2)
                for tag,weight in [("inverse_degree",w),("pairs",np.ones(len(q)))]:
                    for k in ["delta","any_delta","observed","swapped","better","worse","ties"]:
                        val,dd=univariate(q[k],q.orig,weight)
                        metrics.append(dict(**inf,weighting=tag,metric=k,**jack(val,dd,dd.index)))
    agg("swaps_flow",flow)
    log(agg("swaps",metrics).query("weighting=='inverse_degree' and metric=='delta'")[["cohort","route","rule","n","pairs","countries","value","lo","hi","p"]].round(3).to_string(index=False))
if __name__=="__main__":pairs()
