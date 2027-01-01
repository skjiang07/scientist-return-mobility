"""Verify the post hoc design checks against the archived Figure 2 estimates.

These accounting identities need only summary tables. For a check on the
underlying feasible assignments see analysis/check_cycles.py.
"""
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "aggregate"


def table(name):
    with (HERE/(name+".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def eq(x,y):
    assert math.isclose(float(x),float(y),abs_tol=1e-7,rel_tol=1e-8), (x,y)


def take(rows,**kwargs):
    row, = [r for r in rows if all(r[k]==v for k,v in kwargs.items())]
    return row


def panel_b():
    rows = table("panel_b_audit")
    targets = table("specialty")
    assert len(rows)==3
    n = sum(int(r["n"]) for r in rows)
    assert n==5048
    for key,side in [("full_nofit","before"),("full","after")]:
        t = take(targets,subset=key)
        eq(t["n"],n)
        eq(t["events"],sum(int(r["observed_local"]) for r in rows))
        eq(t["flips"],sum(int(r["n"]) for r in rows if r["status"]=="variable_both"
                          or (side=="before" and r["status"]=="newly_fixed")))
        eq(t["value"],sum(float(r["contribution_"+side+"_pp"]) for r in rows))
        for r in rows:
            v = 100*(int(r["observed_local"])-float(r["expected_"+side]))/n
            eq(v,r["contribution_"+side+"_pp"])
            if r["status"]=="fixed_both" or (side=="after" and r["status"]=="newly_fixed"):
                eq(v,0)
            eq(r["change_pp"],float(r["contribution_after_pp"])-float(r["contribution_before_pp"]))
    print("Figure 3c. Paired contributions sum to the two published estimates.")


def masks():
    bench = HERE.parent/"benchmarks/table"
    def read(name):
        with (bench/("fit_mask_"+name+".csv")).open(encoding="utf-8-sig", newline="") as h:
            return list(csv.DictReader(h))
    ref = take(read("summary"),quantity="x")
    draws = read("draws")
    sample = [float(r["x"]) for r in draws if r["source"]=="random"]
    assert len(sample)==int(ref["draws"])==120
    eq(sum(sample)/len(sample),ref["random_mean"])
    eq(float(ref["after_val"])-float(ref["random_mean"]),ref["actual_minus_random"])
    for raw,subset,target in [("actual","full","after_val"),("ref","full_nofit","before_val")]:
        eq(take(draws,source=raw)["x"],ref[target])
        eq(take(table("specialty"),subset=subset)["value"],ref[target])
    print("Verified the historical 120-mask diagnostic.")


def panel_c():
    limits = table("panel_c_limits")
    assert len(limits)==4
    arms = table("panel_c_audit")
    direct = table("direct_gap")
    joint = table("panel_c_joint")
    parts = table("panel_c_contributions")
    previous = table("standardised_cohort")
    assert (len(arms), len(joint), len(parts))==(4,6,24)
    for balance in ("field","domain"):
        sub = [r for r in direct if r["pool"]=="main" and r["groups"]==balance]
        cohort = [r for r in previous if r["pool"]=="main" and r["groups"]==balance and r["reps"]=="1000"]
        frame = take(cohort,stat="obs")
        for rule,row in [("Fh","expected_hub"),("Fb","expected_supply")]:
            z=take(limits,balance=balance,rule=rule)
            for k,m in [("n","N"),("strata","strata"),("mass_per_arm","mass")]:
                eq(z[k],frame[m])
            eq(z["observed_gap_pp"],frame["delta"])
            eq(z["expected_gap_pp"],take(sub,stat=row)["delta"])
            eq(z["min_gap_pp"],float(z["min_hub_pct"])-float(z["max_other_pct"]))
            eq(z["max_gap_pp"],float(z["max_hub_pct"])-float(z["min_other_pct"]))
            for k in ["expected_gap_pp","observed_gap_pp"]:
                assert float(z["min_gap_pp"]) <= float(z[k]) <= float(z["max_gap_pp"])
        before=take(limits,balance=balance,rule="Fh")
        after=take(limits,balance=balance,rule="Fb")
        assert float(before["min_gap_pp"])<=float(after["min_gap_pp"])
        assert float(before["max_gap_pp"])>=float(after["max_gap_pp"])
        for arm in ("H","U"):
            a = take(arms,balance=balance,arm=arm)
            eq(a["n"],int(frame["Nh"]) if arm=="H" else int(frame["N"])-int(frame["Nh"]))
            eq(a["weighted_mass"],frame["mass"])
            assert 0 <= int(a["can_vary_after"]) <= int(a["can_vary_before"]) <= int(a["n"])
            assert 0 <= float(a["weighted_can_vary_after_pct"]) <= float(a["weighted_can_vary_before_pct"]) <= 100
            for key,stat in [("observed_pct","obs"),("expected_pct","expected_supply"),("excess_pp","real")]:
                eq(a[key],take(sub,stat=stat)[arm])
            eq(float(a["observed_pct"])-float(a["expected_pct"]),a["excess_pp"])
            eq(a["two_local_groups_pct"],take(cohort,stat="two")[arm])
        for test in ("person_before","person_after","count_after"):
            q = take(joint,balance=balance,measure=test)
            eq(q["strata"],frame["strata"])
            eq(q["mass_per_arm"],frame["mass"])
            eq(q["share_with_both_pct"],100*int(q["mass_with_both"])/int(q["mass_per_arm"]))
            block = [r for r in parts if r["balance"]==balance and r["measure"]==test]
            assert len(block)==4
            eq(sum(int(r["strata"]) for r in block),q["strata"])
            eq(sum(int(r["mass_per_arm"]) for r in block),q["mass_per_arm"])
            eq(take(block,variation="both")["mass_per_arm"],q["mass_with_both"])
            for name in ("both","neither","hub_only","other_only"):
                r = take(block,variation=name)
                eq(r["strata"],q[name])
                eq(float(r["observed_contribution"])-float(r["expected_contribution"]),r["excess_contribution"])
            eq(take(block,variation="neither")["excess_contribution"],0)
            for col,stats in [("observed",("obs","obs")),("expected",("expected_hub","expected_supply")),
                              ("excess",("coarse","real"))]:
                stat = stats[0 if test=="person_before" else 1]
                eq(sum(float(r[col+"_contribution"]) for r in block),take(sub,stat=stat)["delta"])
    print("Figure 3d. Verified both arms, joint exchange support, attainable extrema and contributions.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panel_b()
    masks()
    panel_c()
