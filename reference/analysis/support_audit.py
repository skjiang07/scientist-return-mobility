"""Diagnostic for the number of returnees who can change local status in Figure 2c.

Run only on the confidential outputs of replay.py. The exports contain
only aggregated arm and design summaries. No worker, institution, cell or country identifiers leave
the working directory. This check does not redefine the inference sample.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def run(w: Path):
    if not __debug__:
        raise SystemExit("Enable assertion checks.")
    if w.is_relative_to(ROOT) or not (w/"estimates.ok").is_file():
        raise SystemExit("Run estimates in a private workspace first.")
    x = pd.read_parquet(w / "private/exposure_main.pq")
    x = x[~x.linked & ~x.identifier & (x.logpapers > 0)].copy()
    keys = ["orig", "period", "field", "h0"]
    x = x[x.groupby(keys + ["number_band", "size_band"]).a.transform("size") >= 2]
    by = x.groupby(keys, sort=True).agg(n=("a","size"), obs=("S","sum"),
        n_domains=("dom","nunique"), domain=("dom","first"),
        at_least_two=("same_topic_two","sum")).reset_index()
    c = pd.read_csv(w / "private/cells_main.csv")
    assert len(c) == len(by) and by.n_domains.max() == 1
    for i,j in [("orig","country"),("period","period"),("h0","hub"),("n","n"),("obs","obs")]:
        assert (by[i] == c[j]).all()
    for col in ["domain","field","at_least_two"]:
        c[col]=by[col]
    assert c.n.sum() == 3532 and c.coarse_v.sum() == 1105 and c.real_v.sum() == 651
    assert np.all(c.real_v <= c.coarse_v)
    # Origin-count constraints shrink the support. A person with a fixed
    # local status has zero residual for every allowed complete assignment.
    assert c.loc[c.real_v.eq(0),"real"].abs().max() < 1e-8
    results = []
    joint = []
    slices = []
    reference = pd.read_csv(ROOT / "current/aggregate/standardised_cohort.csv")
    for kind in ("field", "domain"):
        strata = ["country", "period", kind]
        arm = strata + ["hub"]
        mass = c.groupby(arm).n.sum().unstack().dropna().min(axis=1).rename("mass")
        keep = c.merge(mass.reset_index(), on=strata, validate="m:1")
        keep["weight"] = keep.mass / keep.groupby(arm).n.transform("sum")
        rows = reference.query("pool == 'main' and groups == @kind and reps == 1000").set_index("stat")
        # Distinguish any individually variable local outcome from
        # at least one possible change in the number local in the stratum.
        # Domain balancing aggregates the field-level assignments.
        for key, measure in [("coarse_v","person_before"),
                             ("real_v","person_after"),
                             ("agg_change_n","count_after")]:
            bins = keep.groupby(arm)[key].sum().unstack()
            assert bins.index.equals(mass.index) and not bins.isna().any().any()
            switches = bins > 0
            both = switches.all(axis=1)
            hub_only = switches[1] & ~switches[0]
            other_only = switches[0] & ~switches[1]
            neither = ~switches.any(axis=1)
            assert (both | hub_only | other_only | neither).all()
            joint.append(dict(balance=kind, measure=measure, strata=len(mass),
                both=int(both.sum()),hub_only=int(hub_only.sum()),
                other_only=int(other_only.sum()),neither=int(neither.sum()),
                countries_with_both=mass[both].index.get_level_values("country").nunique(),
                mass_per_arm=int(mass.sum()),mass_with_both=int(mass[both].sum()),
                share_with_both_pct=100*mass[both].sum()/mass.sum()))
            # Attribute the published contrast to parts of the design. Keep
            # the original denominator for all four entries in a comparison.
            comp = "coarse" if measure=="person_before" else "real"
            totals = (keep.assign(e=keep.weight*keep[comp],
                                  o=keep.weight*keep.obs)
                          .groupby(arm)[["e","o"]].sum().unstack())
            assert totals.index.equals(mass.index)
            assert np.max(np.abs(totals["e"].where(~switches,0))) < 1.e-7
            for label, pick in [("both",both),("hub_only",hub_only),
                               ("other_only",other_only),("neither",neither)]:
                m = int(mass[pick].sum())
                val = totals.loc[pick].sum()*100/mass.sum()
                gap = val["o",1]-val["o",0]
                net = val["e",1]-val["e",0]
                slices.append(dict(balance=kind,measure=measure,variation=label,
                    strata=int(pick.sum()),mass_per_arm=m,observed_contribution=gap,
                    expected_contribution=gap-net,excess_contribution=net))
        for hub, z in keep.groupby("hub", sort=False):
            side = "H" if hub == 1 else "U"
            denom = (z.n*z.weight).sum()
            assert np.isclose(denom,mass.sum())
            def share(col):
                return 100.0 * (z[col] * z.weight).sum() / denom
            for measure,target in [("obs","obs"),("real","real"),("coarse","coarse"),("at_least_two","two")]:
                assert np.isclose(share(measure), rows.loc[target,side], atol=1e-7)
            results.append(dict(balance=kind, arm=side, n=int(z.n.sum()), cells=len(z),
                weighted_mass=round(float(denom),6), can_vary_before=int(z.coarse_v.sum()),
                can_vary_after=int(z.real_v.sum()), weighted_can_vary_before_pct=share("coarse_v"),
                weighted_can_vary_after_pct=share("real_v"), observed_pct=share("obs"),
                expected_pct=share("obs")-share("real"), excess_pp=share("real"),
                two_local_groups_pct=share("at_least_two")))
    out = pd.DataFrame(results).sort_values(["balance","arm"]).reset_index(drop=True)
    out.to_csv(w/"table/panel_c_audit.csv",index=False,float_format="%.12g")
    print(out.round(4).to_string(index=False))
    paired = pd.DataFrame(joint)
    paired.to_csv(w/"table/panel_c_joint.csv",index=False,float_format="%.12g")
    print(paired.round(4).to_string(index=False))
    target=ROOT / "current/aggregate/panel_c_joint.csv"
    if target.is_file():
        pd.testing.assert_frame_equal(paired,pd.read_csv(target),check_dtype=False,rtol=1e-7,atol=1e-7)
        print("Checked the joint variation of both origin types.")
    parts = pd.DataFrame(slices)
    for c in ["observed_contribution","expected_contribution","excess_contribution"]:
        parts.loc[parts[c].abs()<1e-10,c] = 0
    parts.to_csv(w/"table/panel_c_contributions.csv",index=False,float_format="%.12g")
    print(parts.query("balance == 'field' and measure == 'count_after'").round(5).to_string(index=False))
    target=ROOT / "current/aggregate/panel_c_contributions.csv"
    if target.is_file():
        pd.testing.assert_frame_equal(parts,pd.read_csv(target),check_dtype=False,rtol=1e-7,atol=1e-7)
        print("Checked the additive contributions.")
    baseline=ROOT / "current/aggregate/panel_c_audit.csv"
    if baseline.is_file():
        pd.testing.assert_frame_equal(out,pd.read_csv(baseline),check_dtype=False,rtol=1e-7,atol=1e-7)
        print("Verified both panels against the stored support audit.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",required=True,type=Path)
    run(parser.parse_args().work.resolve())
