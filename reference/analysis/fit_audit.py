"""Post hoc support diagnostic for Figure 2b. No individual records are exported.

Recompute both assignments first. Decompose the change in the matched
excess over the original 5,048 people, without ever re-solving selected rows.
The groups are defined by feasibility under the two exchanges. All numbers
describe the design and are unsuitable for causal interpretation.
"""
from pathlib import Path
import argparse
import os
import sys
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def review(work: Path) -> None:
    if not __debug__:
        raise SystemExit("Enable assertion checks.")
    if work.is_relative_to(ROOT) or not (work / "profiles.ok").is_file():
        raise SystemExit("Start with the confidential outputs of replay.py --stage profiles.")
    os.umask(0o077)
    os.environ.update(T=str(work), R=str(work), S=str(work), P=str(work),
                      NUMBA_CACHE_DIR=str(work/"numba"))
    sys.path.insert(0, str(HERE/"topics"))
    from stats24 import Study, scheme, solve, fingerprint

    obj = Study("main")
    data = obj.d
    eligible = data[(~data.linked) & (~data.identifier) & (data.papers > 0)]
    blocks = []
    for key, block in eligible.groupby(scheme["F"], sort=True):
        if len(block) < 2:
            continue
        ix = block.index.values
        pair = obj.pair(ix, "identifier")
        local = pair[4]
        record = dict(obs=local.diagonal().astype(float))
        for flag, label in [(False, "before"), (True, "after")]:
            allowed = obj.allowed(pair, "bar", flag)
            assert allowed.diagonal().all()
            ans = solve(allowed, local, fingerprint(9034, key, "identifier"), 45000)
            record[label] = (ans["p"] * local).sum(axis=1)
            record[label + "_free"] = ans["flips"].astype(bool)
        blocks.append(pd.DataFrame(record))
    f = pd.concat(blocks, ignore_index=True)
    assert len(f) == 5048
    assert (f.before_free | ~f.after_free).all()
    ref = pd.read_csv(ROOT/"current/aggregate/specialty.csv").set_index("subset")
    for label,key in [("before", "full_nofit"), ("after", "full")]:
        fixed = ~f[label+"_free"]
        np.testing.assert_allclose(f.loc[fixed, label], f.loc[fixed,"obs"], atol=1e-9)
        assert (~fixed).sum() == ref.loc[key,"flips"]
        np.testing.assert_allclose(f[label].mean()*100, ref.loc[key,"expected"], atol=1e-8)
    rows = []
    for status,mask in [("fixed_both", ~f.before_free),
                        ("newly_fixed", f.before_free & ~f.after_free),
                        ("variable_both", f.after_free)]:
        b = f.loc[mask]
        before = 100*(b.obs-b.before).sum()/len(f)
        after = 100*(b.obs-b.after).sum()/len(f)
        rows.append(dict(status=status,n=len(b),observed_local=int(b.obs.sum()),
                         expected_before=b.before.sum(),expected_after=b.after.sum(),
                         contribution_before_pp=before,contribution_after_pp=after,
                         change_pp=after-before))
    out = pd.DataFrame(rows)
    assert out.n.sum()==len(f)
    np.testing.assert_allclose(out.contribution_before_pp.sum(),ref.loc["full_nofit","value"])
    np.testing.assert_allclose(out.contribution_after_pp.sum(),ref.loc["full","value"])
    out.to_csv(work/"table/panel_b_audit.csv", index=False, float_format="%.12g")
    print(out.round(4).to_string(index=False))
    target = ROOT/"current/aggregate/panel_b_audit.csv"
    if target.exists():
        pd.testing.assert_frame_equal(out,pd.read_csv(target),check_dtype=False,rtol=1e-7,atol=1e-7)
        print("Verified the paired support accounting.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    review(p.parse_args().work.resolve())
