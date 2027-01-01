"""Replay the earlier exploratory row-count check for the two Figure 2b estimates.

Use a separate read of the local profiles. This is a design diagnostic. Its
empirical spread across masks is not a confidence interval across countries.
"""
from pathlib import Path
import os
import sys
import argparse
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def run(w: Path) -> None:
    if not __debug__ or w.is_relative_to(ROOT) or not (w/"profiles.ok").is_file():
        raise SystemExit("Run the profile stage first. Leave assertions enabled.")
    os.umask(0o077)
    os.environ.update(T=str(w), S=str(w), R=str(w), P=str(w), NUMBA_CACHE_DIR=str(w/"numba"))
    sys.path.insert(0,str(HERE/"topics"))
    from mask24 import Study, generate
    obj = Study("main")
    for tag, fit in [("unlinked",False), ("joint",True)]:
        obj.outcome(tag+"_hi",professional=fit,sweeps=45000,seed=9034,force=True)
    generate(figure2b_only=True)
    for tag in ("mask_draws","mask_summary"):
        found = pd.read_csv(w/"table"/(tag+".csv"))
        saved = pd.read_csv(ROOT/"current/benchmarks/table"/("fit_"+tag+".csv"))
        pd.testing.assert_frame_equal(found,saved,rtol=1e-7,atol=1e-7,check_exact=False)
    print("Verified the archived 120 random eligibility masks.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",required=True,type=Path)
    run(p.parse_args().work.resolve())
